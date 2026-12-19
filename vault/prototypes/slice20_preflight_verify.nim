## Build Slice 20 Pre-Flight Combined End-to-End Verification Prototype
## Verifies all four Slice 20 subsystems together on live nim-physics types
## across float32 & float64, ARC & ORC, serial & parallel (T=1, T=4).

import std/[math, strformat, times]
import ../../src/nim_physics/math/[vec3, mat3, quat, transform]
import ../../src/nim_physics/determinism
import ../../src/nim_physics/dynamics/[spatial, articulation]
import ../../src/nim_physics/fluid/kernels
import ../../src/nim_physics/parallel/pool

# ============================================================================
# 1. Thermal & Phase-Change Constitutive Primitives (universal-rheology3d-nim v1.1.0)
# ============================================================================

type
  ThermalViscKind* = enum
    tvkNone
    tvkArrhenius    ## mu(T) = muRef * exp(activationTemp * (1/T - 1/Tref))
    tvkVft          ## mu(T) = muInf * exp(B / max(T - T0, eps))
    tvkMushyZone    ## mu(T, fl) = muLiquid(T) * (1 + mushyFactor * (1 - fl)^2 / (fl^3 + eps))

  ThermalPhaseDef*[T: SomeFloat] = object
    enabled*: bool
    conductivity*: T       ## k (W/(m*K))
    specificHeat*: T       ## c_p (J/(kg*K))
    latentHeat*: T         ## L (J/kg), 0 = sensible heat only
    tSolidus*: T           ## T_s (K)
    tLiquidus*: T          ## T_l (K), > tSolidus when latentHeat > 0
    tRef*: T               ## Reference initial temperature (K)

  ThermalViscDef*[T: SomeFloat] = object
    kind*: ThermalViscKind
    muRef*: T              ## Reference viscosity at tRef (or muInf for VFT)
    tRef*: T               ## Reference temperature (K) for Arrhenius
    activationTemp*: T     ## E_a / R (K) for Arrhenius, or B (K) for VFT
    vftT0*: T              ## Vogel temperature T_0 (K) for VFT
    mushyFactor*: T        ## Carman-Kozeny / mushy stiffness multiplier
    mushyYieldMax*: T      ## Extra solid-phase yield stress tauY_s * (1 - fl)
    muMin*: T
    muMax*: T

  EnthalpyState*[T: SomeFloat] = object
    temp*: T
    liquidFrac*: T
    dH_dT*: T              ## Effective specific heat c_eff = c_p + L * df_l/dT

func clearyConductance*[T: SomeFloat](kI, kJ: T): T {.inline.} =
  ## Cleary & Monaghan (1999) harmonic-mean thermal conductance 4 k_i k_j / (k_i + k_j).
  let s = kI + kJ
  if s <= T(0): T(0) else: T(4) * kI * kJ / s

func enthalpyFromTemp*[T: SomeFloat](tp: ThermalPhaseDef[T]; temp: T): T {.inline.} =
  let cp = max(tp.specificHeat, T(1e-12))
  if tp.latentHeat <= T(0) or tp.tLiquidus <= tp.tSolidus:
    return cp * temp
  let fl = clamp((temp - tp.tSolidus) / (tp.tLiquidus - tp.tSolidus), T(0), T(1))
  cp * temp + tp.latentHeat * fl

func evalEnthalpyState*[T: SomeFloat](tp: ThermalPhaseDef[T]; H: T): EnthalpyState[T] {.inline.} =
  let cp = max(tp.specificHeat, T(1e-12))
  if tp.latentHeat <= T(0) or tp.tLiquidus <= tp.tSolidus:
    return EnthalpyState[T](temp: H / cp, liquidFrac: T(1), dH_dT: cp)
  let hS = cp * tp.tSolidus
  let hL = cp * tp.tLiquidus + tp.latentHeat
  if H <= hS:
    EnthalpyState[T](temp: H / cp, liquidFrac: T(0), dH_dT: cp)
  elif H >= hL:
    EnthalpyState[T](temp: (H - tp.latentHeat) / cp, liquidFrac: T(1), dH_dT: cp)
  else:
    let dT = tp.tLiquidus - tp.tSolidus
    let cEff = cp + tp.latentHeat / dT
    let fl = (H - hS) / (hL - hS)
    let temp = tp.tSolidus + fl * dT
    EnthalpyState[T](temp: temp, liquidFrac: fl, dH_dT: cEff)

func evalThermalViscosity*[T: SomeFloat](
  tv: ThermalViscDef[T]; temp, liquidFrac: T
): tuple[mu: T, extraYield: T] {.inline.} =
  if tv.kind == tvkNone:
    return (T(0), T(0))
  let lo = max(T(0), tv.muMin)
  let hi = max(lo, tv.muMax)
  var mu = tv.muRef
  var yExtra = T(0)
  case tv.kind
  of tvkNone: discard
  of tvkArrhenius:
    let tSafe = max(temp, T(1.0))
    let tRef = max(tv.tRef, T(1.0))
    let arg = clamp(tv.activationTemp * (T(1) / tSafe - T(1) / tRef), T(-40), T(40))
    mu = tv.muRef * exp(arg)
  of tvkVft:
    let dT = max(temp - tv.vftT0, T(1.0))
    let arg = clamp(tv.activationTemp / dT, T(-40), T(40))
    mu = tv.muRef * exp(arg)
  of tvkMushyZone:
    let fl = clamp(liquidFrac, T(0), T(1))
    let tSafe = max(temp, T(1.0))
    let tRef = max(tv.tRef, T(1.0))
    let baseMu =
      if tv.activationTemp != T(0):
        tv.muRef * exp(clamp(tv.activationTemp * (T(1) / tSafe - T(1) / tRef), T(-40), T(40)))
      else:
        tv.muRef
    let oneMinusFl = T(1) - fl
    let mush = T(1) + tv.mushyFactor * (oneMinusFl * oneMinusFl) / (fl * fl * fl + T(1e-3))
    mu = baseMu * mush
    yExtra = tv.mushyYieldMax * oneMinusFl
  (clamp(mu, lo, hi), yExtra)

# ============================================================================
# 2. Articulation O(L) M*u + O(N_pairs + L*nDof) CRBA Assembly + Dense Cholesky
# ============================================================================

proc artTotalDof[T: SomeFloat](art: Articulation[T]): int {.inline.} =
  (if art.floatingBase: 6 else: 0) + art.nV

proc artForwardVel[T: SomeFloat](
  art: Articulation[T]; u: openArray[T]; outV: var seq[SpatialVec[T]]
) =
  ## Computes link spatial velocities v_l = J_l * u in O(L).
  let n = art.links.len
  let baseOff = if art.floatingBase: 6 else: 0
  for i in 0 ..< n:
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      outV[0] = spatialVec(vec3(u[0], u[1], u[2]), vec3(u[3], u[4], u[5]))
    else:
      let vp = if link.parent < 0: zeroSpatialVec[T]() else: applyMotion(art.xParent[i], outV[link.parent])
      let vOff = baseOff + int(art.vOffset[i])
      case link.jointKind
      of ajFixed: outV[i] = vp
      of ajRevolute: outV[i] = vp + spatialVec(link.axis * u[vOff], zeroVec3[T]())
      of ajPrismatic: outV[i] = vp + spatialVec(zeroVec3[T](), link.axis * u[vOff])
      of ajSpherical: outV[i] = vp + spatialVec(vec3(u[vOff], u[vOff+1], u[vOff+2]), zeroVec3[T]())

proc artMassMatrixVec[T: SomeFloat](
  art: Articulation[T];
  u: openArray[T];
  vBuf: var seq[SpatialVec[T]];
  fBuf: var seq[SpatialVec[T]];
  outMu: var seq[T];
  addExtraLinkWrench: bool = false,
) =
  ## Computes outMu = M(q) * u (+ J^T fBuf if addExtraLinkWrench) in O(L).
  let n = art.links.len
  let baseOff = if art.floatingBase: 6 else: 0
  artForwardVel(art, u, vBuf)
  for i in 0 ..< n:
    let mv = art.linkInertia[i] * vBuf[i]
    if addExtraLinkWrench:
      fBuf[i] = fBuf[i] + mv
    else:
      fBuf[i] = mv
  for i in countdown(n - 1, 0):
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      outMu[0] = fBuf[0].ang.x; outMu[1] = fBuf[0].ang.y; outMu[2] = fBuf[0].ang.z
      outMu[3] = fBuf[0].lin.x; outMu[4] = fBuf[0].lin.y; outMu[5] = fBuf[0].lin.z
      break
    let vOff = baseOff + int(art.vOffset[i])
    case link.jointKind
    of ajFixed: discard
    of ajRevolute:
      outMu[vOff] = dot(link.axis, fBuf[i].ang) + link.armature * u[vOff]
    of ajPrismatic:
      outMu[vOff] = dot(link.axis, fBuf[i].lin) + link.armature * u[vOff]
    of ajSpherical:
      outMu[vOff]   = fBuf[i].ang.x + link.armature * u[vOff]
      outMu[vOff+1] = fBuf[i].ang.y + link.armature * u[vOff+1]
      outMu[vOff+2] = fBuf[i].ang.z + link.armature * u[vOff+2]
    if link.parent >= 0:
      let p = int(link.parent)
      fBuf[p] = fBuf[p] + applyForceInv(art.xParent[i], fBuf[i])

func addOuterProductSpatial[T: SomeFloat](
  s: var SpatialInertia[T]; c: T; w: SpatialVec[T]
) {.inline.} =
  ## s += c * (w * w^T) where w = [ang; lin] is a 6D spatial wrench vector.
  let ax = w.ang.x; let ay = w.ang.y; let az = w.ang.z
  let lx = w.lin.x; let ly = w.lin.y; let lz = w.lin.z
  let cax = c * ax; let cay = c * ay; let caz = c * az
  let clx = c * lx; let cly = c * ly; let clz = c * lz
  s.I.cols[0].x += cax * ax; s.I.cols[0].y += cax * ay; s.I.cols[0].z += cax * az
  s.I.cols[1].x += cay * ax; s.I.cols[1].y += cay * ay; s.I.cols[1].z += cay * az
  s.I.cols[2].x += caz * ax; s.I.cols[2].y += caz * ay; s.I.cols[2].z += caz * az
  # H = ang * lin^T (column k of H is ang * lin_k)
  s.H.cols[0].x += cax * lx; s.H.cols[0].y += cay * lx; s.H.cols[0].z += caz * lx
  s.H.cols[1].x += cax * ly; s.H.cols[1].y += cay * ly; s.H.cols[1].z += caz * ly
  s.H.cols[2].x += cax * lz; s.H.cols[2].y += cay * lz; s.H.cols[2].z += caz * lz
  s.M.cols[0].x += clx * lx; s.M.cols[0].y += clx * ly; s.M.cols[0].z += clx * lz
  s.M.cols[1].x += cly * lx; s.M.cols[1].y += cly * ly; s.M.cols[1].z += cly * lz
  s.M.cols[2].x += clz * lx; s.M.cols[2].y += clz * ly; s.M.cols[2].z += clz * lz

proc assembleArtCrbaEff[T: SomeFloat](
  art: Articulation[T];
  dLinkSp: openArray[SpatialInertia[T]];
  icBuf: var seq[SpatialInertia[T]];
  outA: var seq[T]; # row-major nDof x nDof
) =
  ## Exact O(L * nDof) CRBA assembly of A_art = M(q) + D_art from I_l^eff = I_l + D_l^sp.
  let n = art.links.len
  let nd = artTotalDof(art)
  let baseOff = if art.floatingBase: 6 else: 0
  for i in 0 ..< nd * nd: outA[i] = T(0)
  for i in 0 ..< n:
    icBuf[i] = art.linkInertia[i] + dLinkSp[i]
  # Backward composite inertia accumulation
  for i in countdown(n - 1, 0):
    let p = int(art.links[i].parent)
    if p >= 0:
      icBuf[p] = icBuf[p] + transformInertiaToParent(art.xParent[i], icBuf[i])
  # Helper to project a single force F in link i's frame up to all ancestor DOFs
  template projectUp(i: int; colIdx: int; f0: SpatialVec[T]) =
    var f = f0
    var cur = i
    while cur >= 0:
      let link = art.links[cur]
      if cur == 0 and art.floatingBase:
        let vals = [f.ang.x, f.ang.y, f.ang.z, f.lin.x, f.lin.y, f.lin.z]
        for r in 0 ..< 6:
          outA[r * nd + colIdx] = vals[r]
          outA[colIdx * nd + r] = vals[r]
        break
      let vOff = baseOff + int(art.vOffset[cur])
      case link.jointKind
      of ajFixed: discard
      of ajRevolute:
        let val = dot(link.axis, f.ang)
        outA[vOff * nd + colIdx] = val
        outA[colIdx * nd + vOff] = val
      of ajPrismatic:
        let val = dot(link.axis, f.lin)
        outA[vOff * nd + colIdx] = val
        outA[colIdx * nd + vOff] = val
      of ajSpherical:
        let vals = [f.ang.x, f.ang.y, f.ang.z]
        for k in 0 ..< 3:
          outA[(vOff + k) * nd + colIdx] = vals[k]
          outA[colIdx * nd + (vOff + k)] = vals[k]
      if link.parent >= 0:
        f = applyForceInv(art.xParent[cur], f)
        cur = int(link.parent)
      else:
        break

  for i in 0 ..< n:
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      let basis = [
        spatialVec(vec3(T(1), T(0), T(0)), zeroVec3[T]()),
        spatialVec(vec3(T(0), T(1), T(0)), zeroVec3[T]()),
        spatialVec(vec3(T(0), T(0), T(1)), zeroVec3[T]()),
        spatialVec(zeroVec3[T](), vec3(T(1), T(0), T(0))),
        spatialVec(zeroVec3[T](), vec3(T(0), T(1), T(0))),
        spatialVec(zeroVec3[T](), vec3(T(0), T(0), T(1))),
      ]
      for c in 0 ..< 6:
        let f = icBuf[0] * basis[c]
        let vals = [f.ang.x, f.ang.y, f.ang.z, f.lin.x, f.lin.y, f.lin.z]
        for r in 0 ..< 6:
          outA[r * nd + c] = vals[r]
      continue
    let vOff = baseOff + int(art.vOffset[i])
    case link.jointKind
    of ajFixed: discard
    of ajRevolute:
      let s = spatialVec(link.axis, zeroVec3[T]())
      let f = icBuf[i] * s
      projectUp(i, vOff, f)
      outA[vOff * nd + vOff] += link.armature
    of ajPrismatic:
      let s = spatialVec(zeroVec3[T](), link.axis)
      let f = icBuf[i] * s
      projectUp(i, vOff, f)
      outA[vOff * nd + vOff] += link.armature
    of ajSpherical:
      let basis = [
        spatialVec(vec3(T(1), T(0), T(0)), zeroVec3[T]()),
        spatialVec(vec3(T(0), T(1), T(0)), zeroVec3[T]()),
        spatialVec(vec3(T(0), T(0), T(1)), zeroVec3[T]()),
      ]
      for k in 0 ..< 3:
        let f = icBuf[i] * basis[k]
        projectUp(i, vOff + k, f)
        outA[(vOff + k) * nd + (vOff + k)] += link.armature

proc factorDenseCholesky[T: SomeFloat](A: openArray[T]; n: int; L: var seq[T]): bool =
  ## Lower-triangular Cholesky A = L * L^T (zero-alloc, row-major n x n).
  for i in 0 ..< n * n: L[i] = T(0)
  for i in 0 ..< n:
    for j in 0 .. i:
      var s = A[i * n + j]
      for k in 0 ..< j:
        s -= L[i * n + k] * L[j * n + k]
      if i == j:
        if s <= T(1e-24):
          return false
        L[i * n + j] = sqrt(s)
      else:
        L[i * n + j] = s / L[j * n + j]
  true

proc solveDenseCholesky[T: SomeFloat](
  L: openArray[T]; n: int; rhs: openArray[T]; yBuf, outX: var seq[T]
) =
  for i in 0 ..< n:
    var s = rhs[i]
    for k in 0 ..< i: s -= L[i * n + k] * yBuf[k]
    yBuf[i] = s / L[i * n + i]
  for i in countdown(n - 1, 0):
    var s = yBuf[i]
    for k in i + 1 ..< n: s -= L[k * n + i] * outX[k]
    outX[i] = s / L[i * n + i]

# ============================================================================
# 3. Deterministic 64-Element Chunk Dot Reduction (T=1 == T=4 == T=8)
# ============================================================================

type
  DotChunkCtx[T: SomeFloat] = object
    a, b: ptr UncheckedArray[T]
    n: int
    chunkSums: ptr UncheckedArray[T]

proc dotChunkWorker[T: SomeFloat](startChunk, endChunk: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr DotChunkCtx[T]](rawCtx)
  for ch in startChunk ..< endChunk:
    let s = ch * 64
    let e = min(s + 64, c.n)
    var acc = T(0)
    for i in s ..< e:
      acc += c.a[i] * c.b[i]
    c.chunkSums[ch] = acc

proc deterministicDot[T: SomeFloat](
  a, b: openArray[T]; chunkSums: var seq[T]; pool: ptr ForkJoinPool
): T =
  let n = a.len
  if n == 0: return T(0)
  let nChunks = (n + 63) div 64
  if chunkSums.len < nChunks: chunkSums.setLen(nChunks)
  var ctx = DotChunkCtx[T](
    a: cast[ptr UncheckedArray[T]](unsafeAddr a[0]),
    b: cast[ptr UncheckedArray[T]](unsafeAddr b[0]),
    n: n,
    chunkSums: cast[ptr UncheckedArray[T]](addr chunkSums[0]),
  )
  if pool != nil and nChunks > 1:
    pool[].parallelFor(nChunks, 1, dotChunkWorker[T], addr ctx)
  else:
    dotChunkWorker[T](0, nChunks, addr ctx)
  var total = T(0)
  for ch in 0 ..< nChunks:
    total += chunkSums[ch]
  total

# ============================================================================
# 4. Combined Verification Tests
# ============================================================================

proc buildTestArticulation[T: SomeFloat](floating: bool; nLinks: int): Articulation[T] =
  var art = initArticulation[T](floatingBase = floating)
  let mass = T(0.15)
  let Icom = identity3[T]() * T(0.002)
  for i in 0 ..< nLinks:
    let parent = if i == 0: -1'i32 else: int32(i - 1)
    let jKind =
      if i == 0 and floating: ajFixed
      elif i == 2 and nLinks >= 4: ajSpherical
      elif i == 3 and nLinks >= 5: ajPrismatic
      elif i == 4 and nLinks >= 6: ajFixed
      else: ajRevolute
    let xT = if i == 0: identitySpatialTransform[T]()
             else: SpatialTransform[T](E: identity3[T](), r: vec3(T(0.2), T(0), T(0)))
    var ldef = defaultArtLinkDef[T](parent, jKind, mass, Icom, xT)
    ldef.axis = if (i mod 2) == 0: vec3(T(0), T(0), T(1)) else: vec3(T(0), T(1), T(0))
    ldef.armature = T(0.005)
    discard art.addLink(ldef)
  art.finalizeArticulation()
  if floating:
    art.basePos = vec3(T(0), T(0), T(0))
    art.baseRot = quatFromAxisAngle(vec3(T(0), T(0), T(1)), T(0.25))
  for i in 0 ..< art.nQ:
    if art.q[i] == T(0): art.q[i] = T(0.15)
  # Re-normalize any spherical quaternions
  for i in 0 ..< art.links.len:
    if art.links[i].jointKind == ajSpherical:
      let qOff = art.qOffset[i]
      let qn = normalize(quat(T(0.1), T(0.2), T(-0.15), T(0.95)))
      art.q[qOff] = qn.x; art.q[qOff+1] = qn.y; art.q[qOff+2] = qn.z; art.q[qOff+3] = qn.w
  art.forwardKinematics()
  art

proc runAllChecks[T: SomeFloat](label: string) =
  echo fmt"=== Slice 20 Pre-Flight Verification ({label}) ==="

  # --- Check A: CRBA Exact Assembly (floating + fixed + rev + pris + sph + fixed-link + armature) ---
  for floating in [false, true]:
    let art = buildTestArticulation[T](floating, 8)
    let nd = artTotalDof(art)
    var dLink = newSeq[SpatialInertia[T]](art.links.len)
    # Synthetic SPD boundary damping on every link (including ajFixed link 4!)
    for l in 0 ..< art.links.len:
      let xW = art.xWorld[l]
      let pt = xW.r + vec3(T(0.05), T(0.03), T(-0.02))
      let eHat = normalize(vec3(T(0.6), T(-0.7), T(0.4)))
      let rW = pt - xW.r
      let w = spatialVec(xW.E * cross(rW, eHat), xW.E * eHat)
      addOuterProductSpatial(dLink[l], T(12.5 + float(l) * 3.1), w)
    var icBuf = newSeq[SpatialInertia[T]](art.links.len)
    var A = newSeq[T](nd * nd)
    assembleArtCrbaEff(art, dLink, icBuf, A)

    # Compare against exact column-by-column O(L) matvec (M + D)*e_k
    var eCol = newSeq[T](nd)
    var vBuf = newSeq[SpatialVec[T]](art.links.len)
    var fBuf = newSeq[SpatialVec[T]](art.links.len)
    var colOut = newSeq[T](nd)
    var maxErr = T(0)
    var maxSym = T(0)
    for c in 0 ..< nd:
      for k in 0 ..< nd: eCol[k] = if k == c: T(1) else: T(0)
      artForwardVel(art, eCol, vBuf)
      for l in 0 ..< art.links.len:
        fBuf[l] = dLink[l] * vBuf[l]
      artMassMatrixVec(art, eCol, vBuf, fBuf, colOut, addExtraLinkWrench = true)
      for r in 0 ..< nd:
        let err = abs(A[r * nd + c] - colOut[r])
        if err > maxErr: maxErr = err
        let sym = abs(A[r * nd + c] - A[c * nd + r])
        if sym > maxSym: maxSym = sym

    var L = newSeq[T](nd * nd)
    let okChol = factorDenseCholesky(A, nd, L)
    var rhs = newSeq[T](nd)
    var yBuf = newSeq[T](nd)
    var xSol = newSeq[T](nd)
    for i in 0 ..< nd: rhs[i] = T(sin(float(i + 1) * 1.3))
    solveDenseCholesky(L, nd, rhs, yBuf, xSol)
    var resMax = T(0)
    for r in 0 ..< nd:
      var ax = T(0)
      for c in 0 ..< nd: ax += A[r * nd + c] * xSol[c]
      let e = abs(ax - rhs[r])
      if e > resMax: resMax = e
    echo fmt"  [CRBA floating={floating} nd={nd}] asmErr={maxErr:.3e} symErr={maxSym:.3e} cholOk={okChol} solveRes={resMax:.3e}"
    let tol = when T is float32: T(5e-3) else: T(1e-11)
    doAssert okChol and maxErr <= tol and maxSym <= tol and resMax <= tol

  # --- Check B: Thermal Cleary-Monaghan dT-PCG + Kelvin offset + Solid Coupling + Parallel Hash ---
  block:
    const N = 64
    let dx = T(0.05)
    let h = T(2.1) * dx
    let kern = initFluidKernel[T](h, fkWendlandC2)
    let rho0 = T(1000.0)
    let m = rho0 * dx * dx * dx
    let cp = T(4000.0)
    let kTherm = T(500.0)
    let dt = T(0.05) # High Fo > 5!
    let eps2 = T(0.01) * kern.h2
    var pos = newSeq[Vec3[T]](N)
    var temp = newSeq[T](N)
    for i in 0 ..< N:
      pos[i] = vec3(T(i) * dx, T(0), T(0))
      temp[i] = if i < N div 2: T(1000.0) else: T(1001.0) # 1000 K offset + 1 K jump!
    # Coupled dynamic solid at x = 31.5*dx with C_s = 10 * m * cp, T_s = 1005 K
    let solidPos = vec3(T(31.5) * dx, T(0), T(0))
    let solidC = T(10.0) * m * cp
    let solidK = T(500.0)
    var solidT = T(1005.0)
    let e0 = block:
      var s = solidC * solidT
      for i in 0 ..< N: s += m * cp * temp[i]
      s

    # Precompute symmetric conductances g_ij = (m_i m_j / rho_i rho_j) * cleary(k_i, k_j) * (-x_ij . gradW) / (r^2 + eps2)
    proc solveThermal(pool: ptr ForkJoinPool): tuple[tOut: seq[T], sOut: T, iters: int] =
      let nTot = N + 1
      var tCur = temp
      var sCur = solidT
      # Solve (C + dt * G) * dT = -dt * G * T^n via PCG
      var b = newSeq[T](nTot)
      var diag = newSeq[T](nTot)
      for i in 0 ..< N: diag[i] = m * cp
      diag[N] = solidC
      for i in 0 ..< N:
        for j in i + 1 ..< N:
          let xij = pos[i] - pos[j]
          let r2 = lengthSq(xij)
          if r2 < kern.h2 and r2 > T(1e-24):
            let r = sqrt(r2)
            let gW = evalGradW(kern, xij, r)
            let gij = (m * m / (rho0 * rho0)) * clearyConductance(kTherm, kTherm) * (-dot(xij, gW)) / (r2 + eps2)
            let flux = dt * gij * (tCur[i] - tCur[j])
            b[i] -= flux; b[j] += flux
            diag[i] += dt * gij; diag[j] += dt * gij
        let xis = pos[i] - solidPos
        let r2 = lengthSq(xis)
        if r2 < kern.h2 and r2 > T(1e-24):
          let r = sqrt(r2)
          let gW = evalGradW(kern, xis, r)
          let gis = (m * m / (rho0 * rho0)) * clearyConductance(kTherm, solidK) * (-dot(xis, gW)) / (r2 + eps2)
          let flux = dt * gis * (tCur[i] - sCur)
          b[i] -= flux; b[N] += flux
          diag[i] += dt * gis; diag[N] += dt * gis

      template applyA(x: openArray[T]; ax: var seq[T]) =
        for i in 0 ..< N: ax[i] = m * cp * x[i]
        ax[N] = solidC * x[N]
        for i in 0 ..< N:
          for j in i + 1 ..< N:
            let xij = pos[i] - pos[j]
            let r2 = lengthSq(xij)
            if r2 < kern.h2 and r2 > T(1e-24):
              let r = sqrt(r2)
              let gW = evalGradW(kern, xij, r)
              let gij = (m * m / (rho0 * rho0)) * clearyConductance(kTherm, kTherm) * (-dot(xij, gW)) / (r2 + eps2)
              let f = dt * gij * (x[i] - x[j])
              ax[i] += f; ax[j] -= f
          let xis = pos[i] - solidPos
          let r2 = lengthSq(xis)
          if r2 < kern.h2 and r2 > T(1e-24):
            let r = sqrt(r2)
            let gW = evalGradW(kern, xis, r)
            let gis = (m * m / (rho0 * rho0)) * clearyConductance(kTherm, solidK) * (-dot(xis, gW)) / (r2 + eps2)
            let f = dt * gis * (x[i] - x[N])
            ax[i] += f; ax[N] -= f

      var dT = newSeq[T](nTot)
      var r = b
      var z = newSeq[T](nTot)
      var p = newSeq[T](nTot)
      var ap = newSeq[T](nTot)
      var chunks = newSeq[T](4)
      for i in 0 ..< nTot:
        z[i] = r[i] / diag[i]
        p[i] = z[i]
      var rz = deterministicDot(r, z, chunks, pool)
      let bNorm = sqrt(deterministicDot(b, b, chunks, pool))
      let tol = (when T is float32: T(1e-6) else: T(1e-12)) * max(bNorm, T(1e-12))
      var it = 0
      while it < 80:
        if sqrt(deterministicDot(r, r, chunks, pool)) <= tol: break
        applyA(p, ap)
        let pap = deterministicDot(p, ap, chunks, pool)
        if pap <= T(1e-30): break
        let alpha = rz / pap
        for i in 0 ..< nTot:
          dT[i] += alpha * p[i]
          r[i] -= alpha * ap[i]
          z[i] = r[i] / diag[i]
        let rzNew = deterministicDot(r, z, chunks, pool)
        let beta = rzNew / rz
        for i in 0 ..< nTot: p[i] = z[i] + beta * p[i]
        rz = rzNew
        inc it
      for i in 0 ..< N: tCur[i] += dT[i]
      sCur += dT[N]
      (tCur, sCur, it)

    var pool = initForkJoinPool(4)
    let resSer = solveThermal(nil)
    let resPar = solveThermal(addr pool)
    pool.shutdown()

    var hSer = initStateHasher()
    var hPar = initStateHasher()
    for i in 0 ..< N:
      hSer.update(resSer.tOut[i])
      hPar.update(resPar.tOut[i])
    hSer.update(resSer.sOut); hPar.update(resPar.sOut)
    let hashSer = hSer.finish(); let hashPar = hPar.finish()

    var e1 = solidC * resSer.sOut
    var tMin = resSer.sOut; var tMax = resSer.sOut
    for i in 0 ..< N:
      e1 += m * cp * resSer.tOut[i]
      if resSer.tOut[i] < tMin: tMin = resSer.tOut[i]
      if resSer.tOut[i] > tMax: tMax = resSer.tOut[i]
    let dERel = abs(e1 - e0) / abs(e0)
    let dmpViol = max(T(0), T(1000.0) - tMin) + max(T(0), tMax - T(1005.0))
    echo fmt"  [Thermal dT-PCG + Solid] iters={resSer.iters} |dE|/E={dERel:.3e} dmpViol={dmpViol:.3e} ser==par:{hashSer == hashPar}"
    let eTol = when T is float32: T(1e-6) else: T(1e-13)
    doAssert dERel <= eTol and dmpViol <= (when T is float32: T(1e-4) else: T(1e-11)) and hashSer == hashPar

  # --- Check C: Conservative Enthalpy-Temp Roundtrip + Mushy/Arrhenius Viscosity ---
  block:
    let tp = ThermalPhaseDef[T](
      enabled: true, conductivity: T(2.0), specificHeat: T(2000.0),
      latentHeat: T(334000.0), tSolidus: T(272.0), tLiquidus: T(274.0), tRef: T(273.0)
    )
    let tv = ThermalViscDef[T](
      kind: tvkMushyZone, muRef: T(0.01), tRef: T(274.0), activationTemp: T(1500.0),
      mushyFactor: T(100.0), mushyYieldMax: T(500.0), muMin: T(1e-4), muMax: T(1e4)
    )
    let hSolid = enthalpyFromTemp(tp, T(260.0))
    let sSolid = evalEnthalpyState(tp, hSolid)
    let hMush = enthalpyFromTemp(tp, T(273.0))
    let sMush = evalEnthalpyState(tp, hMush)
    let hLiq = enthalpyFromTemp(tp, T(290.0))
    let sLiq = evalEnthalpyState(tp, hLiq)
    let vSolid = evalThermalViscosity(tv, sSolid.temp, sSolid.liquidFrac)
    let vLiq = evalThermalViscosity(tv, sLiq.temp, sLiq.liquidFrac)
    echo fmt"  [Enthalpy+Mushy] T_s={sSolid.temp:.2f}(fl={sSolid.liquidFrac:.2f},mu={vSolid.mu:.1f}) T_m={sMush.temp:.2f}(fl={sMush.liquidFrac:.2f}) T_l={sLiq.temp:.2f}(fl={sLiq.liquidFrac:.2f},mu={vLiq.mu:.4f})"
    doAssert abs(sSolid.temp - T(260.0)) < T(1e-3) and sSolid.liquidFrac == T(0)
    doAssert abs(sMush.temp - T(273.0)) < T(1e-3) and abs(sMush.liquidFrac - T(0.5)) < T(1e-3)
    doAssert abs(sLiq.temp - T(290.0)) < T(1e-3) and sLiq.liquidFrac == T(1)
    doAssert vSolid.mu > vLiq.mu * T(1000.0) and vSolid.extraYield == T(500.0) and vLiq.extraYield == T(0)

when isMainModule:
  runAllChecks[float64]("float64")
  runAllChecks[float32]("float32")
  echo "ALL SLICE 20 PRE-FLIGHT CHECKS PASSED!"
