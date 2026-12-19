## Cycle 72 (Slot 0) Research Prototype:
## Unified Viscoplastic / Granular PBF & Non-Newtonian Rheology
## (Weiler et al. 2018 Matrix-Free Block-Jacobi PCG + Papanastasiou 1987
##  Bingham / Herschel-Bulkley + Drucker-Prager / Jop et al. 2006 mu(I))
## over live nim-physics ContigSlab + Simd4 PbfFluidSystem[T].

import std/[math, strformat, monotimes, times, sequtils]
import ../../src/nim_physics/math/[vec3, simd4]
import ../../src/nim_physics/determinism
import ../../src/nim_physics/parallel/pool
import ../../src/nim_physics/fluid/[kernels, boundary, pbf_solver]

type
  FluidRheologyKind* = enum
    rkNone             ## Default: XSPH-only fast path (0 overhead)
    rkNewtonian        ## Constant dynamic viscosity mu0
    rkPowerLaw         ## Ostwald-de Waele: K * gdot^(n-1)
    rkBingham          ## Papanastasiou Bingham: muP + tauY * (1 - exp(-m*gdot))/gdot
    rkHerschelBulkley  ## Papanastasiou HB: K * gdot^(n-1) + tauY * (1 - exp(-m*gdot))/gdot
    rkDruckerPrager    ## Granular: tauY(p) = c_g + mu(I)*max(p,0), muEff = muP + tauY(p)*pap(gdot)

  FluidRheologyDef*[T: SomeFloat] = object
    kind*: FluidRheologyKind
    viscosity*: T       ## Newtonian mu0 or Bingham/DP plastic viscosity muP (Pa*s)
    consistencyK*: T    ## Power-law / Herschel-Bulkley consistency K (Pa*s^n)
    flowIndexN*: T      ## Power-law / HB exponent n (1.0 = Bingham, <1 shear-thinning, >1 shear-thickening)
    yieldStress*: T     ## Static yield stress tauY0 or granular cohesion c_g (Pa)
    frictionMuS*: T     ## Drucker-Prager static friction tan(phi) (dimensionless)
    frictionMu2*: T     ## Optional Jop et al. (2006) mu(I) upper friction (<= muS disables mu(I))
    inertialI0*: T      ## Jop et al. (2006) reference inertial number I0 (default 0.279)
    regM*: T            ## Papanastasiou regularization parameter m (s), default 100.0
    muMin*: T           ## Lower viscosity clamp (Pa*s)
    muMax*: T           ## Upper viscosity clamp (Pa*s), e.g. 1e4..1e5
    boundarySlip*: T    ## 1.0 = full no-slip wall viscosity, 0.0 = free-slip wall

  SymMat3[T: SomeFloat] = object
    xx, xy, xz, yy, yz, zz: T

  RheologyScratch*[T: SomeFloat] = object
    gdot*: seq[T]         ## Shear-rate invariant per particle (1/s)
    muEff*: seq[T]        ## Effective dynamic viscosity per particle (Pa*s)
    vol*: seq[T]          ## Particle volume V_i = m_i / rho_i
    diagInv*: seq[SymMat3[T]]  ## 3x3 Block-Jacobi preconditioner A_ii^{-1}
    # PCG vectors (SoA for Simd4 & cache locality)
    vx*, vy*, vz*: seq[T]
    bx*, by*, bz*: seq[T]
    rx*, ry*, rz*: seq[T]
    zx*, zy*, zz*: seq[T]
    px*, py*, pz*: seq[T]
    apx*, apy*, apz*: seq[T]
    chunkSums*: seq[T]    ## Deterministic fixed-chunk reduction buffer

func defaultRheology*[T: SomeFloat](): FluidRheologyDef[T] =
  FluidRheologyDef[T](
    kind: rkNone,
    viscosity: T(0),
    consistencyK: T(0),
    flowIndexN: T(1),
    yieldStress: T(0),
    frictionMuS: T(0),
    frictionMu2: T(0),
    inertialI0: T(0.279),
    regM: T(100.0),
    muMin: T(0),
    muMax: T(1e4),
    boundarySlip: T(1.0),
  )

func papFactor[T: SomeFloat](m, gdot: T): T {.inline.} =
  ## Evaluates (1 - exp(-m * gdot)) / gdot with Taylor series for small m*gdot (zero 0/0 NaN).
  let x = m * gdot
  if x < T(1e-4):
    m * (T(1) - x * (T(0.5) - x * T(1.0 / 6.0)))
  elif x > T(40.0):
    T(1) / gdot
  else:
    (T(1) - exp(-x)) / gdot

func evalEffectiveViscosity*[T: SomeFloat](
    r: FluidRheologyDef[T]; gdot, pressure, restDensity, particleSpacing: T
): T {.inline.} =
  case r.kind
  of rkNone:
    return T(0)
  of rkNewtonian:
    return clamp(r.viscosity, r.muMin, r.muMax)
  of rkPowerLaw:
    let gd = max(gdot, T(1e-4))
    let mu = r.consistencyK * pow(gd, r.flowIndexN - T(1))
    return clamp(mu, r.muMin, r.muMax)
  of rkBingham:
    let mu = r.viscosity + r.yieldStress * papFactor(r.regM, gdot)
    return clamp(mu, r.muMin, r.muMax)
  of rkHerschelBulkley:
    let gd = max(gdot, T(1e-4))
    let mu = r.consistencyK * pow(gd, r.flowIndexN - T(1)) +
             r.yieldStress * papFactor(r.regM, gdot)
    return clamp(mu, r.muMin, r.muMax)
  of rkDruckerPrager:
    let pPos = max(pressure, T(0))
    var muF = r.frictionMuS
    if r.frictionMu2 > r.frictionMuS and r.inertialI0 > T(0) and gdot > T(0):
      let pEff = max(pPos, T(1.0))
      let inert = gdot * particleSpacing / sqrt(pEff / restDensity)
      muF = r.frictionMuS + (r.frictionMu2 - r.frictionMuS) * inert / (r.inertialI0 + inert)
    let tauY = r.yieldStress + muF * pPos
    let mu = r.viscosity + tauY * papFactor(r.regM, gdot)
    return clamp(mu, r.muMin, r.muMax)

func invertSymMat3[T: SomeFloat](a: SymMat3[T]): SymMat3[T] {.inline.} =
  let c00 = a.yy * a.zz - a.yz * a.yz
  let c01 = a.xz * a.yz - a.xy * a.zz
  let c02 = a.xy * a.yz - a.xz * a.yy
  let c11 = a.xx * a.zz - a.xz * a.xz
  let c12 = a.xy * a.xz - a.xx * a.yz
  let c22 = a.xx * a.yy - a.xy * a.xy
  let det = a.xx * c00 + a.xy * c01 + a.xz * c02
  if det > T(1e-30):
    let invD = T(1) / det
    SymMat3[T](
      xx: c00 * invD, xy: c01 * invD, xz: c02 * invD,
      yy: c11 * invD, yz: c12 * invD, zz: c22 * invD,
    )
  else:
    let d = if a.xx > T(1e-30): T(1) / a.xx else: T(0)
    SymMat3[T](xx: d, yy: d, zz: d)

proc ensureRheologyScratch*[T: SomeFloat](rs: var RheologyScratch[T]; n: int) =
  let nChunks = (n + 63) shr 6
  if rs.gdot.len < n:
    rs.gdot.setLen(n); rs.muEff.setLen(n); rs.vol.setLen(n); rs.diagInv.setLen(n)
    rs.vx.setLen(n); rs.vy.setLen(n); rs.vz.setLen(n)
    rs.bx.setLen(n); rs.by.setLen(n); rs.bz.setLen(n)
    rs.rx.setLen(n); rs.ry.setLen(n); rs.rz.setLen(n)
    rs.zx.setLen(n); rs.zy.setLen(n); rs.zz.setLen(n)
    rs.px.setLen(n); rs.py.setLen(n); rs.pz.setLen(n)
    rs.apx.setLen(n); rs.apy.setLen(n); rs.apz.setLen(n)
  if rs.chunkSums.len < nChunks:
    rs.chunkSums.setLen(nChunks)

# --- Parallel Workers over ContigSlab ---

type
  RheoCtx[T: SomeFloat] = object
    n: int
    dt, invH, h, h2, epsR2, cGradW, vol0, invRho0Ref, restDensity, sp: T
    isMultiphase: bool
    px, py, pz: ptr UncheckedArray[T]       # particle positions (SoA)
    vx, vy, vz: ptr UncheckedArray[T]       # velocity or PCG vector p
    outX, outY, outZ: ptr UncheckedArray[T] # Ap or b
    sbx, sby, sbz, sbPsi: ptr UncheckedArray[T]
    hasStatic: bool
    mass, rho, lam, vol, gdot, muEff: ptr UncheckedArray[T]
    diagInv: ptr UncheckedArray[SymMat3[T]]
    phaseId: ptr UncheckedArray[uint16]
    rheologies: ptr UncheckedArray[FluidRheologyDef[T]]
    phaseRho0: ptr UncheckedArray[T]
    # ContigSlab pointers
    ffMax, sbMax: int32
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    sbCnt, sbSlab, sbOvOff, sbOvIdx: ptr UncheckedArray[int32]
    ffHasOv, sbHasOv: bool
    # Dot product pointers
    aX, aY, aZ, bX, bY, bZ: ptr UncheckedArray[T]
    chunkSums: ptr UncheckedArray[T]

func hsum4[T: SomeFloat](v: Float4[T]): T {.inline.} =
  let u = unpack4(v)
  (u[0] + u[1]) + (u[2] + u[3])

func wendlandGradOverR[T: SomeFloat](cGradW, invH, r2: T; h: T): T {.inline.} =
  ## Returns W'(r) / r <= 0 for Wendland C2 (exact r-cancelled form: cGradW * invH * (1-q)^3 / h... wait:
  ## In kernels.nim: gradW(rVec) = (cGradW * (1-q)^3 * q / r) * rVec = (cGradW * invH * (1-q)^3) * rVec!
  ## Notice r cancels COMPLETELY: W'(r)/r = cGradW * invH * (1-q)^3 <= 0!
  let r = sqrt(r2)
  let q = r * invH
  if q >= T(1): return T(0)
  let omq = T(1) - q
  cGradW * (omq * omq * omq)

proc strainRateAndMuWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr RheoCtx[T]](rawCtx)
  let invH = c.invH
  let h = c.h
  let h2 = c.h2
  let cGradW = c.cGradW
  let invVol0Dt2 = T(1) / (c.vol0 * c.dt * c.dt)

  for i in startIdx ..< endIdx:
    let xi = c.px[i]; let yi = c.py[i]; let zi = c.pz[i]
    let vxi = c.vx[i]; let vyi = c.vy[i]; let vzi = c.vz[i]
    # Velocity gradient L_ab = d v_a / d x_b
    var l00, l01, l02, l10, l11, l12, l20, l21, l22: T

    template accumGrad(xj, yj, zj, vxj, vyj, vzj, vj: T) =
      let dx = xi - xj; let dy = yi - yj; let dz = zi - zj
      let r2 = dx * dx + dy * dy + dz * dz
      if r2 > T(1e-24) and r2 < h2:
        let gwOverR = wendlandGradOverR(cGradW, invH, r2, h)
        let f = vj * gwOverR
        let gx = f * dx; let gy = f * dy; let gz = f * dz
        let dvx = vxj - vxi; let dvy = vyj - vyi; let dvz = vzj - vzi
        l00 += dvx * gx; l01 += dvx * gy; l02 += dvx * gz
        l10 += dvy * gx; l11 += dvy * gy; l12 += dvy * gz
        l20 += dvz * gx; l21 += dvz * gy; l22 += dvz * gz

    let cnt = c.ffCnt[i]
    let base = i * int(c.ffMax)
    let lim = min(cnt, c.ffMax)
    for k in 0 ..< lim:
      let j = int(c.ffSlab[base + k])
      accumGrad(c.px[j], c.py[j], c.pz[j], c.vx[j], c.vy[j], c.vz[j], c.vol[j])
    if c.ffHasOv and cnt > c.ffMax:
      let s = int(c.ffOvOff[i]); let e = int(c.ffOvOff[i + 1])
      for k in s ..< e:
        let j = int(c.ffOvIdx[k])
        accumGrad(c.px[j], c.py[j], c.pz[j], c.vx[j], c.vy[j], c.vz[j], c.vol[j])

    if c.hasStatic:
      let scnt = c.sbCnt[i]
      let sbase = i * int(c.sbMax)
      let slim = min(scnt, c.sbMax)
      for k in 0 ..< slim:
        let b = int(c.sbSlab[sbase + k])
        let vb = c.sbPsi[b] * c.invRho0Ref
        accumGrad(c.sbx[b], c.sby[b], c.sbz[b], T(0), T(0), T(0), vb)
      if c.sbHasOv and scnt > c.sbMax:
        let s = int(c.sbOvOff[i]); let e = int(c.sbOvOff[i + 1])
        for k in s ..< e:
          let b = int(c.sbOvIdx[k])
          let vb = c.sbPsi[b] * c.invRho0Ref
          accumGrad(c.sbx[b], c.sby[b], c.sbz[b], T(0), T(0), T(0), vb)

    let tr3 = (l00 + l11 + l22) * T(1.0 / 3.0)
    let d00 = l00 - tr3
    let d11 = l11 - tr3
    let d22 = l22 - tr3
    let d01 = T(0.5) * (l01 + l10)
    let d02 = T(0.5) * (l02 + l20)
    let d12 = T(0.5) * (l12 + l21)
    let dd = d00 * d00 + d11 * d11 + d22 * d22 + T(2) * (d01 * d01 + d02 * d02 + d12 * d12)
    let gd = sqrt(T(2) * dd)
    c.gdot[i] = gd

    let pid = if c.isMultiphase: int(c.phaseId[i]) else: 0
    let pI = -c.lam[i] * invVol0Dt2
    let rho0I = if c.isMultiphase: c.phaseRho0[pid] else: c.restDensity
    c.muEff[i] = evalEffectiveViscosity(c.rheologies[pid], gd, pI, rho0I, c.sp)

proc buildDiagWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr RheoCtx[T]](rawCtx)
  let invH = c.invH; let h = c.h; let h2 = c.h2
  let cGradW = c.cGradW; let epsR2 = c.epsR2; let dt10 = T(10) * c.dt

  for i in startIdx ..< endIdx:
    let xi = c.px[i]; let yi = c.py[i]; let zi = c.pz[i]
    let vi = c.vol[i]; let mui = c.muEff[i]; let mi = c.mass[i]
    var a = SymMat3[T](xx: mi, yy: mi, zz: mi)

    if mui > T(0):
      template accumPair(xj, yj, zj, vj, muPair: T) =
        let dx = xi - xj; let dy = yi - yj; let dz = zi - zj
        let r2 = dx * dx + dy * dy + dz * dz
        if r2 > T(1e-24) and r2 < h2:
          let negGwOverR = -wendlandGradOverR(cGradW, invH, r2, h)
          let w = dt10 * vi * vj * muPair * negGwOverR / (r2 + epsR2)
          a.xx += w * dx * dx
          a.xy += w * dx * dy
          a.xz += w * dx * dz
          a.yy += w * dy * dy
          a.yz += w * dy * dz
          a.zz += w * dz * dz

      let cnt = c.ffCnt[i]
      let base = i * int(c.ffMax)
      let lim = min(cnt, c.ffMax)
      for k in 0 ..< lim:
        let j = int(c.ffSlab[base + k])
        let muj = c.muEff[j]
        if muj > T(0):
          let muHarm = T(2) * mui * muj / (mui + muj)
          accumPair(c.px[j], c.py[j], c.pz[j], c.vol[j], muHarm)
      if c.ffHasOv and cnt > c.ffMax:
        let s = int(c.ffOvOff[i]); let e = int(c.ffOvOff[i + 1])
        for k in s ..< e:
          let j = int(c.ffOvIdx[k])
          let muj = c.muEff[j]
          if muj > T(0):
            let muHarm = T(2) * mui * muj / (mui + muj)
            accumPair(c.px[j], c.py[j], c.pz[j], c.vol[j], muHarm)

      if c.hasStatic:
        let pid = if c.isMultiphase: int(c.phaseId[i]) else: 0
        let muWall = mui * c.rheologies[pid].boundarySlip
        if muWall > T(0):
          let scnt = c.sbCnt[i]
          let sbase = i * int(c.sbMax)
          let slim = min(scnt, c.sbMax)
          for k in 0 ..< slim:
            let b = int(c.sbSlab[sbase + k])
            let vb = c.sbPsi[b] * c.invRho0Ref
            accumPair(c.sbx[b], c.sby[b], c.sbz[b], vb, muWall)
          if c.sbHasOv and scnt > c.sbMax:
            let s = int(c.sbOvOff[i]); let e = int(c.sbOvOff[i + 1])
            for k in s ..< e:
              let b = int(c.sbOvIdx[k])
              let vb = c.sbPsi[b] * c.invRho0Ref
              accumPair(c.sbx[b], c.sby[b], c.sbz[b], vb, muWall)

    c.diagInv[i] = invertSymMat3(a)

proc spmvSimdWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  ## Matrix-free A * v using 4-wide Simd4 over ContigSlab fluid-fluid & static boundary neighbors.
  ## Bitwise-identical across serial, T=1..8, and SSE2 == AVX2.
  let c = cast[ptr RheoCtx[T]](rawCtx)
  let invH = c.invH; let h = c.h; let h2 = c.h2
  let cGradW = c.cGradW; let epsR2 = c.epsR2; let dt10 = T(10) * c.dt
  let vOne = splat4(T(1))
  let vZero = splat4(T(0))
  let vTwo = splat4(T(2))
  let vInvH = splat4(invH)
  let vH2 = splat4(h2)
  let vEpsMin = splat4(T(1e-24))
  let vEpsR2 = splat4(epsR2)
  let vNegCGradWInvH = splat4(-cGradW)

  for i in startIdx ..< endIdx:
    let xi = c.px[i]; let yi = c.py[i]; let zi = c.pz[i]
    let vxi = c.vx[i]; let vyi = c.vy[i]; let vzi = c.vz[i]
    let mi = c.mass[i]; let vi = c.vol[i]; let mui = c.muEff[i]

    var ax = mi * vxi
    var ay = mi * vyi
    var az = mi * vzi

    if mui > T(0):
      let sXi = splat4(xi); let sYi = splat4(yi); let sZi = splat4(zi)
      let sVxi = splat4(vxi); let sVyi = splat4(vyi); let sVzi = splat4(vzi)
      let vMui = splat4(mui)
      let vPref = splat4(dt10 * vi)

      let cnt = c.ffCnt[i]
      let base = i * int(c.ffMax)
      let lim = min(cnt, c.ffMax)
      var k = 0
      while k + 4 <= lim:
        let j0 = int(c.ffSlab[base + k])
        let j1 = int(c.ffSlab[base + k + 1])
        let j2 = int(c.ffSlab[base + k + 2])
        let j3 = int(c.ffSlab[base + k + 3])
        let dx = sXi - set4(c.px[j0], c.px[j1], c.px[j2], c.px[j3])
        let dy = sYi - set4(c.py[j0], c.py[j1], c.py[j2], c.py[j3])
        let dz = sZi - set4(c.pz[j0], c.pz[j1], c.pz[j2], c.pz[j3])
        let r2 = dx * dx + dy * dy + dz * dz
        let muj = set4(c.muEff[j0], c.muEff[j1], c.muEff[j2], c.muEff[j3])
        let vj = set4(c.vol[j0], c.vol[j1], c.vol[j2], c.vol[j3])
        let r = sqrt4(r2)
        let q = r * vInvH
        let omq = max4(vOne - q, vZero)
        let omq3 = omq * omq * omq
        let denomMu = max4(vMui + muj, vEpsMin)
        let muHarm = (vTwo * vMui * muj) / denomMu
        let validMask = and4(cmpGt4(r2, vEpsMin), cmpLt4(r2, vH2))
        let w = maskZero4(validMask, vPref * vj * muHarm * vNegCGradWInvH * omq3 / (r2 + vEpsR2))
        let dvx = sVxi - set4(c.vx[j0], c.vx[j1], c.vx[j2], c.vx[j3])
        let dvy = sVyi - set4(c.vy[j0], c.vy[j1], c.vy[j2], c.vy[j3])
        let dvz = sVzi - set4(c.vz[j0], c.vz[j1], c.vz[j2], c.vz[j3])
        let s = w * (dvx * dx + dvy * dy + dvz * dz)
        ax += hsum4(s * dx)
        ay += hsum4(s * dy)
        az += hsum4(s * dz)
        k += 4

      template scalarPair(xj, yj, zj, vxj, vyj, vzj, vj, muPair: T) =
        let dx = xi - xj; let dy = yi - yj; let dz = zi - zj
        let r2 = dx * dx + dy * dy + dz * dz
        if r2 > T(1e-24) and r2 < h2:
          let negGwOverR = -wendlandGradOverR(cGradW, invH, r2, h)
          let w = dt10 * vi * vj * muPair * negGwOverR / (r2 + epsR2)
          let s = w * ((vxi - vxj) * dx + (vyi - vyj) * dy + (vzi - vzj) * dz)
          ax += s * dx; ay += s * dy; az += s * dz

      while k < lim:
        let j = int(c.ffSlab[base + k])
        let muj = c.muEff[j]
        if muj > T(0):
          let muHarm = T(2) * mui * muj / (mui + muj)
          scalarPair(c.px[j], c.py[j], c.pz[j], c.vx[j], c.vy[j], c.vz[j], c.vol[j], muHarm)
        inc k
      if c.ffHasOv and cnt > c.ffMax:
        let s = int(c.ffOvOff[i]); let e = int(c.ffOvOff[i + 1])
        for m in s ..< e:
          let j = int(c.ffOvIdx[m])
          let muj = c.muEff[j]
          if muj > T(0):
            let muHarm = T(2) * mui * muj / (mui + muj)
            scalarPair(c.px[j], c.py[j], c.pz[j], c.vx[j], c.vy[j], c.vz[j], c.vol[j], muHarm)

      if c.hasStatic:
        let pid = if c.isMultiphase: int(c.phaseId[i]) else: 0
        let muWall = mui * c.rheologies[pid].boundarySlip
        if muWall > T(0):
          let scnt = c.sbCnt[i]
          let sbase = i * int(c.sbMax)
          let slim = min(scnt, c.sbMax)
          for m in 0 ..< slim:
            let b = int(c.sbSlab[sbase + m])
            let vb = c.sbPsi[b] * c.invRho0Ref
            scalarPair(c.sbx[b], c.sby[b], c.sbz[b], T(0), T(0), T(0), vb, muWall)
          if c.sbHasOv and scnt > c.sbMax:
            let s = int(c.sbOvOff[i]); let e = int(c.sbOvOff[i + 1])
            for m in s ..< e:
              let b = int(c.sbOvIdx[m])
              let vb = c.sbPsi[b] * c.invRho0Ref
              scalarPair(c.sbx[b], c.sby[b], c.sbz[b], T(0), T(0), T(0), vb, muWall)

    c.outX[i] = ax
    c.outY[i] = ay
    c.outZ[i] = az

proc dotChunkWorker[T: SomeFloat](startChunk, endChunk: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr RheoCtx[T]](rawCtx)
  let n = c.n
  for ch in startChunk ..< endChunk:
    let s = ch shl 6
    let e = min(s + 64, n)
    var acc = T(0)
    for i in s ..< e:
      acc += c.aX[i] * c.bX[i] + c.aY[i] * c.bY[i] + c.aZ[i] * c.bZ[i]
    c.chunkSums[ch] = acc

proc deterministicDot[T: SomeFloat](
    ctx: var RheoCtx[T]; n: int; poolPtr: ptr ForkJoinPool;
    ax, ay, az, bx, by, bz: var seq[T]; chunkSums: var seq[T]
): T =
  let nChunks = (n + 63) shr 6
  ctx.aX = cast[ptr UncheckedArray[T]](addr ax[0])
  ctx.aY = cast[ptr UncheckedArray[T]](addr ay[0])
  ctx.aZ = cast[ptr UncheckedArray[T]](addr az[0])
  ctx.bX = cast[ptr UncheckedArray[T]](addr bx[0])
  ctx.bY = cast[ptr UncheckedArray[T]](addr by[0])
  ctx.bZ = cast[ptr UncheckedArray[T]](addr bz[0])
  ctx.chunkSums = cast[ptr UncheckedArray[T]](addr chunkSums[0])
  if poolPtr != nil and nChunks >= 4:
    poolPtr[].parallelFor(nChunks, 1, dotChunkWorker[T], addr ctx)
  else:
    dotChunkWorker[T](0, nChunks, addr ctx)
  var total = T(0)
  for ch in 0 ..< nChunks:
    total += chunkSums[ch]
  total

proc applyRheologyImplicitPcg*[T: SomeFloat](
    f: var PbfFluidSystem[T];
    rs: var RheologyScratch[T];
    rheologies: openArray[FluidRheologyDef[T]];
    dt: T;
    maxIters: int = 30;
    relTol: T = T(1e-5);
    poolPtr: ptr ForkJoinPool = nil;
): int =
  ## Solves (M - dt * L_visc(mu_eff)) v^{n+1} = M v^* via Matrix-Free Block-Jacobi PCG
  ## over ContigSlab + Simd4. Returns iterations used. Zero steady-state allocations.
  let n = f.pos.len
  if n == 0: return 0
  ensureRheologyScratch(rs, n)

  let sp = f.cfg.particleSpacing
  let vol0 = sp * sp * sp
  var phaseRho0: array[16, T]
  if f.isMultiphase:
    for p in 0 ..< min(f.phases.len, 16):
      phaseRho0[p] = f.phases[p].restDensity

  for i in 0 ..< n:
    let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
    let rhoI = max(f.scratch.rho[i], T(0.5) * (if f.isMultiphase: phaseRho0[int(f.phaseId[i])] else: f.cfg.restDensity))
    rs.vol[i] = mi / rhoI
    rs.vx[i] = f.vel[i].x
    rs.vy[i] = f.vel[i].y
    rs.vz[i] = f.vel[i].z
    rs.bx[i] = mi * f.vel[i].x
    rs.by[i] = mi * f.vel[i].y
    rs.bz[i] = mi * f.vel[i].z

  let hasStatic = f.staticBoundaryPos.len > 0 and f.scratch.sbSlab.active
  var massTmp: seq[T]
  if not f.isMultiphase:
    # Reuse rs.apx temporarily? No, avoid alloc by handling single-phase mass cleanly via vol0*rho0
    discard

  var ctx = RheoCtx[T](
    n: n, dt: dt, invH: f.kernel.invH, h: f.kernel.h, h2: f.kernel.h2,
    epsR2: T(0.01) * f.kernel.h2, cGradW: f.kernel.cGradW,
    vol0: vol0, invRho0Ref: T(1) / f.cfg.restDensity, restDensity: f.cfg.restDensity, sp: sp,
    isMultiphase: f.isMultiphase,
    px: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]),
    py: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]),
    pz: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]),
    vx: cast[ptr UncheckedArray[T]](addr rs.vx[0]),
    vy: cast[ptr UncheckedArray[T]](addr rs.vy[0]),
    vz: cast[ptr UncheckedArray[T]](addr rs.vz[0]),
    outX: cast[ptr UncheckedArray[T]](addr rs.apx[0]),
    outY: cast[ptr UncheckedArray[T]](addr rs.apy[0]),
    outZ: cast[ptr UncheckedArray[T]](addr rs.apz[0]),
    sbx: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosX[0]) else: nil,
    sby: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosY[0]) else: nil,
    sbz: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosZ[0]) else: nil,
    sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
    hasStatic: hasStatic,
    mass: if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pMass[0])
          else: cast[ptr UncheckedArray[T]](addr rs.gdot[0]), # overwritten below for single-phase
    rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
    lam: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]),
    vol: cast[ptr UncheckedArray[T]](addr rs.vol[0]),
    gdot: cast[ptr UncheckedArray[T]](addr rs.gdot[0]),
    muEff: cast[ptr UncheckedArray[T]](addr rs.muEff[0]),
    diagInv: cast[ptr UncheckedArray[SymMat3[T]]](addr rs.diagInv[0]),
    phaseId: if f.isMultiphase: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
    rheologies: cast[ptr UncheckedArray[FluidRheologyDef[T]]](unsafeAddr rheologies[0]),
    phaseRho0: cast[ptr UncheckedArray[T]](addr phaseRho0[0]),
    ffMax: f.scratch.ffSlab.maxSlab, sbMax: f.scratch.sbSlab.maxSlab,
    ffCnt: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]),
    ffSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]),
    ffOvOff: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]),
    ffOvIdx: if f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
    sbCnt: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.counts[0]) else: nil,
    sbSlab: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.slab[0]) else: nil,
    sbOvOff: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovOff[0]) else: nil,
    sbOvIdx: if hasStatic and f.scratch.sbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovIdx[0]) else: nil,
    ffHasOv: f.scratch.ffSlab.hasOverflow, sbHasOv: hasStatic and f.scratch.sbSlab.hasOverflow,
  )

  # Step 1: Compute strain rate gdot and effective viscosity muEff
  if poolPtr != nil:
    poolPtr[].parallelFor(n, 64, strainRateAndMuWorker[T], addr ctx)
  else:
    strainRateAndMuWorker[T](0, n, addr ctx)

  # For single-phase, store constant particleMass into rs.gdot (no longer needed after muEff) -> 0 alloc!
  if not f.isMultiphase:
    for i in 0 ..< n: rs.gdot[i] = f.particleMass

  # Step 2: Build 3x3 Block-Jacobi preconditioner A_ii^{-1}
  if poolPtr != nil:
    poolPtr[].parallelFor(n, 64, buildDiagWorker[T], addr ctx)
  else:
    buildDiagWorker[T](0, n, addr ctx)

  # Step 3: Initial residual r = b - A * v
  if poolPtr != nil:
    poolPtr[].parallelFor(n, 64, spmvSimdWorker[T], addr ctx)
  else:
    spmvSimdWorker[T](0, n, addr ctx)

  for i in 0 ..< n:
    let rx = rs.bx[i] - rs.apx[i]
    let ry = rs.by[i] - rs.apy[i]
    let rz = rs.bz[i] - rs.apz[i]
    rs.rx[i] = rx; rs.ry[i] = ry; rs.rz[i] = rz
    let d = rs.diagInv[i]
    let zx = d.xx * rx + d.xy * ry + d.xz * rz
    let zy = d.xy * rx + d.yy * ry + d.yz * rz
    let zz = d.xz * rx + d.yz * ry + d.zz * rz
    rs.zx[i] = zx; rs.zy[i] = zy; rs.zz[i] = zz
    rs.px[i] = zx; rs.py[i] = zy; rs.pz[i] = zz

  let bNorm2 = deterministicDot(ctx, n, poolPtr, rs.bx, rs.by, rs.bz, rs.bx, rs.by, rs.bz, rs.chunkSums)
  let tol2 = max(relTol * relTol * bNorm2, T(1e-24))
  var rzOld = deterministicDot(ctx, n, poolPtr, rs.rx, rs.ry, rs.rz, rs.zx, rs.zy, rs.zz, rs.chunkSums)

  var iters = 0
  if rzOld > T(1e-30):
    ctx.vx = cast[ptr UncheckedArray[T]](addr rs.px[0])
    ctx.vy = cast[ptr UncheckedArray[T]](addr rs.py[0])
    ctx.vz = cast[ptr UncheckedArray[T]](addr rs.pz[0])

    for it in 1 .. maxIters:
      iters = it
      if poolPtr != nil:
        poolPtr[].parallelFor(n, 64, spmvSimdWorker[T], addr ctx)
      else:
        spmvSimdWorker[T](0, n, addr ctx)

      let pAp = deterministicDot(ctx, n, poolPtr, rs.px, rs.py, rs.pz, rs.apx, rs.apy, rs.apz, rs.chunkSums)
      if pAp <= T(1e-30): break
      let alpha = rzOld / pAp

      for i in 0 ..< n:
        rs.vx[i] += alpha * rs.px[i]
        rs.vy[i] += alpha * rs.py[i]
        rs.vz[i] += alpha * rs.pz[i]
        rs.rx[i] -= alpha * rs.apx[i]
        rs.ry[i] -= alpha * rs.apy[i]
        rs.rz[i] -= alpha * rs.apz[i]

      let rNorm2 = deterministicDot(ctx, n, poolPtr, rs.rx, rs.ry, rs.rz, rs.rx, rs.ry, rs.rz, rs.chunkSums)
      if rNorm2 <= tol2: break

      for i in 0 ..< n:
        let rx = rs.rx[i]; let ry = rs.ry[i]; let rz = rs.rz[i]
        let d = rs.diagInv[i]
        rs.zx[i] = d.xx * rx + d.xy * ry + d.xz * rz
        rs.zy[i] = d.xy * rx + d.yy * ry + d.yz * rz
        rs.zz[i] = d.xz * rx + d.yz * ry + d.zz * rz

      let rzNew = deterministicDot(ctx, n, poolPtr, rs.rx, rs.ry, rs.rz, rs.zx, rs.zy, rs.zz, rs.chunkSums)
      let beta = rzNew / rzOld
      rzOld = rzNew
      for i in 0 ..< n:
        rs.px[i] = rs.zx[i] + beta * rs.px[i]
        rs.py[i] = rs.zy[i] + beta * rs.py[i]
        rs.pz[i] = rs.zz[i] + beta * rs.pz[i]

  for i in 0 ..< n:
    f.vel[i] = vec3(rs.vx[i], rs.vy[i], rs.vz[i])
  iters

proc stepWithRheology*[T: SomeFloat](
    f: var PbfFluidSystem[T];
    rs: var RheologyScratch[T];
    rheologies: openArray[FluidRheologyDef[T]];
    dt: T;
    maxPcgIters: int = 30;
    relTol: T = T(1e-5);
    poolPtr: ptr ForkJoinPool = nil;
): int =
  ## Runs PBF substeps with implicit rheology after each PBF substep (reusing ContigSlab!).
  let nSub = max(1, f.cfg.substeps)
  let subDt = dt / T(nSub)
  let savedSub = f.cfg.substeps
  f.cfg.substeps = 1
  var totalIters = 0
  for _ in 0 ..< nSub:
    if poolPtr != nil:
      f.stepParallel(subDt, poolPtr[])
    else:
      f.step(subDt)
    totalIters += applyRheologyImplicitPcg(f, rs, rheologies, subDt, maxPcgIters, relTol, poolPtr)
  f.cfg.substeps = savedSub
  totalIters

# ============================================================================
# BENCHMARKS & VERIFICATION TESTS
# ============================================================================

proc runTest1MomentumAndRotation[T: SomeFloat](label: string) =
  echo &"\n--- [Test 1: {label}] Zero-G 10:1 Multiphase Bingham Momentum & Rigid Rotation ---"
  var cfg = defaultPbfConfig[T](T(0.05))
  cfg.gravity = vec3(T(0), T(0), T(0))
  cfg.xsphViscosity = T(0)
  cfg.vorticityEps = T(0)
  cfg.substeps = 2
  cfg.iterations = 6
  var f = initPbfFluid[T](cfg)
  let pHeavy = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(5000.0), xsphViscosity: T(0), vorticityEps: T(0)))
  let pLight = f.addFluidPhase(FluidPhaseDef[T](restDensity: T(500.0), xsphViscosity: T(0), vorticityEps: T(0)))

  var rheo = @[defaultRheology[T](), defaultRheology[T]()]
  rheo[0].kind = rkBingham; rheo[0].viscosity = T(5.0); rheo[0].yieldStress = T(200.0); rheo[0].regM = T(50.0); rheo[0].muMax = T(5e3)
  rheo[1].kind = rkNewtonian; rheo[1].viscosity = T(1.0); rheo[1].muMax = T(5e3)

  let sp = T(0.05)
  # Two off-center colliding droplets (nonzero angular momentum!)
  for ix in 0 ..< 4:
    for iy in 0 ..< 4:
      for iz in 0 ..< 4:
        let off = vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp)
        f.addFluidParticle(vec3(T(-0.20), T(0.02), T(0)) + off, vec3(T(1.2), T(0.1), T(-0.2)), pHeavy)
        f.addFluidParticle(vec3(T(0.08), T(-0.02), T(0)) + off, vec3(T(-1.5), T(-0.15), T(0.25)), pLight)

  proc calcPLKE(sys: PbfFluidSystem[T]): tuple[p, l: Vec3[T], ke: T] =
    for i in 0 ..< sys.pos.len:
      let m = sys.pMass[i]
      let mv = sys.vel[i] * m
      result.p = result.p + mv
      result.l = result.l + cross(sys.pos[i], mv)
      result.ke += T(0.5) * m * dot(sys.vel[i], sys.vel[i])

  let init0 = calcPLKE(f)
  var rs: RheologyScratch[T]
  let tol = when T is float32: T(1e-6) else: T(1e-12)
  var totIt = 0
  for _ in 0 ..< 25:
    totIt += stepWithRheology(f, rs, rheo, T(1.0 / 60.0), 80, tol)
  let fin = calcPLKE(f)
  let dP = length(fin.p - init0.p)
  let dL = length(fin.l - init0.l)
  echo &"  10:1 Bingham+Newtonian collision (25 frames, avgPcg={float(totIt)/50.0:.1f}): |dP|={float(dP):.3e} |dL|={float(dL):.3e} KE: {float(init0.ke):.4f} -> {float(fin.ke):.4f}"

  # Rigidly rotating Bingham droplet (pure omega x r): strain rate & velocity change must be ~0
  var fRot = initPbfFluid[T](cfg)
  let omega = vec3(T(0), T(0), T(3.0))
  for ix in -2 .. 2:
    for iy in -2 .. 2:
      for iz in -2 .. 2:
        let r = vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp)
        fRot.addFluidParticle(r, cross(omega, r))
  # Build ContigSlab via 1 zero-dt step? Better: rebuild grid + query slab directly via 1 small step or manual
  # Run 1 step with dt = 1e-4 to populate slab, then reset velocities to exact omega x r and call applyRheologyImplicitPcg!
  fRot.step(T(1e-4))
  for i in 0 ..< fRot.pos.len:
    fRot.vel[i] = cross(omega, fRot.pos[i])
  let vBefore = fRot.vel
  var rsRot: RheologyScratch[T]
  let rotRheo = @[rheo[0]]
  let itRot = applyRheologyImplicitPcg(fRot, rsRot, rotRheo, T(1.0 / 60.0), 40, tol)
  var maxDv = T(0)
  for i in 0 ..< fRot.pos.len:
    maxDv = max(maxDv, length(fRot.vel[i] - vBefore[i]))
  echo &"  Rigid-body rotation invariance (omega=3 rad/s, iters={itRot}): max|dv| = {float(maxDv):.3e} m/s"

proc runTest2InclinedPlaneBingham[T: SomeFloat](label: string) =
  echo &"\n--- [Test 2: {label}] 3D Inclined-Plane Bingham Yield-Height Criterion ---"
  # Slab of height H = 0.25 m on 30-deg incline: tau_wall = rho * g * H * sin(30) = 1000 * 9.81 * 0.25 * 0.5 = 1226.25 Pa
  let sp = T(0.05)
  let theta = T(PI / 6.0) # 30 deg
  let gx = T(9.81) * sin(theta)
  let gy = -T(9.81) * cos(theta)
  let tauWall = T(1000.0) * T(9.81) * T(0.25) * sin(theta)

  for (name, tauY, muP) in [
    ("Newtonian (tauY=0, mu=20)", T(0.0), T(20.0)),
    ("Bingham Yielded (tauY=400 < tauWall)", T(400.0), T(20.0)),
    ("Bingham Unyielded (tauY=2000 > tauWall)", T(2000.0), T(20.0)),
  ]:
    var cfg = defaultPbfConfig[T](sp)
    cfg.gravity = vec3(gx, gy, T(0))
    cfg.xsphViscosity = T(0)
    cfg.vorticityEps = T(0)
    cfg.substeps = 2
    cfg.iterations = 6
    var f = initPbfFluid[T](cfg)

    # Static floor (2 layers thick at y = 0, -sp) spanning wide x, z
    var bPos: seq[Vec3[T]]
    for ix in -6 .. 24:
      for iz in -3 .. 7:
        for iy in -1 .. 0:
          bPos.add(vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp))
    f.setStaticBoundaries(bPos)

    # Fluid slab: 5 layers high (H = 0.25 m), 8 x 5 in x, z
    for ix in 0 ..< 8:
      for iy in 1 .. 5:
        for iz in 0 ..< 5:
          f.addFluidParticle(vec3(T(ix) * sp, T(iy) * sp, T(iz) * sp), vec3(T(0), T(0), T(0)))

    var rheo = defaultRheology[T]()
    rheo.kind = if tauY > T(0): rkBingham else: rkNewtonian
    rheo.viscosity = muP
    rheo.yieldStress = tauY
    rheo.regM = T(200.0)
    rheo.muMax = T(2e5)
    rheo.boundarySlip = T(1.0)
    let rArr = @[rheo]

    var rs: RheologyScratch[T]
    let tol = when T is float32: T(1e-5) else: T(1e-8)
    var totIt = 0
    for _ in 0 ..< 60: # 1.0 s
      totIt += stepWithRheology(f, rs, rArr, T(1.0 / 60.0), 60, tol)

    var meanVx = T(0); var maxVx = T(0); var meanDx = T(0)
    for i in 0 ..< f.pos.len:
      meanVx += f.vel[i].x
      maxVx = max(maxVx, f.vel[i].x)
      meanDx += f.pos[i].x
    meanVx /= T(f.pos.len)
    meanDx = meanDx / T(f.pos.len) - T(3.5) * sp
    echo &"  {name:<40} tauW={float(tauWall):.1f} Pa | meanVx={float(meanVx):.4f} m/s maxVx={float(maxVx):.4f} meanDx={float(meanDx):.4f} m avgPcg={float(totIt)/120.0:.1f}"

proc runTest3GranularCollapse[T: SomeFloat](label: string) =
  echo &"\n--- [Test 3: {label}] 3D Granular Column Collapse & Drucker-Prager Angle of Repose ---"
  let sp = T(0.05)

  for (name, kind, phiDeg, cohesion, muP) in [
    ("Water (phi=0, mu=0.05)", rkNewtonian, T(0.0), T(0.0), T(0.05)),
    ("Dry Sand (phi=25 deg, c=0)", rkDruckerPrager, T(25.0), T(0.0), T(1.0)),
    ("Steep Sand (phi=40 deg, c=0)", rkDruckerPrager, T(40.0), T(0.0), T(1.0)),
    ("Wet Sand (phi=25 deg, c=500 Pa)", rkDruckerPrager, T(25.0), T(500.0), T(2.0)),
  ]:
    var cfg = defaultPbfConfig[T](sp)
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    cfg.xsphViscosity = T(0)
    cfg.vorticityEps = T(0)
    cfg.substeps = 2
    cfg.iterations = 6
    var f = initPbfFluid[T](cfg)

    var bPos: seq[Vec3[T]]
    for ix in -14 .. 14:
      for iz in -14 .. 14:
        bPos.add(vec3(T(ix) * sp, T(0), T(iz) * sp))
    f.setStaticBoundaries(bPos)

    # 6 x 8 x 6 column (0.30 x 0.40 x 0.30 m)
    for ix in -3 .. 2:
      for iy in 1 .. 8:
        for iz in -3 .. 2:
          f.addFluidParticle(vec3((T(ix) + T(0.5)) * sp, T(iy) * sp, (T(iz) + T(0.5)) * sp), vec3(T(0), T(0), T(0)))

    var rheo = defaultRheology[T]()
    rheo.kind = kind
    rheo.viscosity = muP
    rheo.yieldStress = cohesion
    rheo.frictionMuS = tan(phiDeg * T(PI / 180.0))
    rheo.regM = T(200.0)
    rheo.muMax = T(5e4)
    rheo.boundarySlip = T(1.0)
    let rArr = @[rheo]

    var rs: RheologyScratch[T]
    let tol = when T is float32: T(1e-5) else: T(1e-7)
    var totIt = 0
    for _ in 0 ..< 90: # 1.5 s
      totIt += stepWithRheology(f, rs, rArr, T(1.0 / 60.0), 50, tol)

    var maxY = T(0); var meanR = T(0); var r90List = newSeq[float](f.pos.len)
    var meanSpeed = T(0)
    for i in 0 ..< f.pos.len:
      maxY = max(maxY, f.pos[i].y)
      let r = sqrt(f.pos[i].x * f.pos[i].x + f.pos[i].z * f.pos[i].z)
      meanR += r
      r90List[i] = float(r)
      meanSpeed += length(f.vel[i])
    meanR /= T(f.pos.len)
    meanSpeed /= T(f.pos.len)
    # Approximate repose angle from peak height and 95th-percentile radius
    var sortedR = r90List
    for a in 0 ..< sortedR.len:
      for b in a + 1 ..< sortedR.len:
        if sortedR[b] < sortedR[a]: swap(sortedR[a], sortedR[b])
    let r95 = sortedR[int(0.95 * float(sortedR.len - 1))]
    let thetaEst = arctan2(float(maxY), max(r95, 1e-6)) * 180.0 / PI
    echo &"  {name:<34} maxY={float(maxY):.3f} m r95={r95:.3f} m theta={thetaEst:5.1f} deg mean|v|={float(meanSpeed):.4f} avgPcg={float(totIt)/180.0:.1f}"

proc runTest4DeterminismAndPerf[T: SomeFloat](label: string) =
  echo &"\n--- [Test 4: {label}] Parallel Determinism (S==T1==T4==T8), 0 Allocs & Throughput ---"
  let sp = T(0.05)

  proc buildSys(nx, ny, nz: int): PbfFluidSystem[T] =
    var cfg = defaultPbfConfig[T](sp)
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    cfg.xsphViscosity = T(0)
    cfg.vorticityEps = T(0)
    cfg.substeps = 1
    cfg.iterations = 4
    result = initPbfFluid[T](cfg)
    for ix in 0 ..< nx:
      for iy in 0 ..< ny:
        for iz in 0 ..< nz:
          result.addFluidParticle(vec3(T(ix) * sp, T(iy + 1) * sp, T(iz) * sp), vec3(T(0.1) * T(iy), T(0), T(0)))

  var rheo = defaultRheology[T]()
  rheo.kind = rkDruckerPrager
  rheo.viscosity = T(2.0)
  rheo.yieldStress = T(100.0)
  rheo.frictionMuS = T(0.5)
  rheo.regM = T(100.0)
  rheo.muMax = T(1e4)
  let rArr = @[rheo]

  # Determinism across Serial, T=1, T=4, T=8
  var hashes: array[4, uint64]
  let tCounts = [0, 1, 4, 8]
  for idx, tc in tCounts:
    var f = buildSys(8, 8, 8)
    var rs: RheologyScratch[T]
    if tc == 0:
      for _ in 0 ..< 5: discard stepWithRheology(f, rs, rArr, T(1.0 / 60.0), 20, T(1e-5), nil)
    else:
      var pool = initForkJoinPool(tc)
      for _ in 0 ..< 5: discard stepWithRheology(f, rs, rArr, T(1.0 / 60.0), 20, T(1e-5), addr pool)
      pool.shutdown()
    hashes[idx] = f.fluidStateHash()

  let allMatch = hashes[0] == hashes[1] and hashes[0] == hashes[2] and hashes[0] == hashes[3]
  echo &"  Hash S={hashes[0]:016X} T1={hashes[1]:016X} T4={hashes[2]:016X} T8={hashes[3]:016X} exact={allMatch}"

  # Zero-alloc check + throughput at N = 8,192 (16 x 32 x 16)
  var fPerf = buildSys(16, 32, 16)
  var rsPerf: RheologyScratch[T]
  var pool8 = initForkJoinPool(8)
  # Warmup 2 steps
  for _ in 0 ..< 2:
    discard stepWithRheology(fPerf, rsPerf, rArr, T(1.0 / 60.0), 15, T(1e-4), addr pool8)

  when defined(nimAllocStats):
    let st0 = getAllocStats()
  let t0 = getMonoTime()
  var totIt = 0
  for _ in 0 ..< 10:
    totIt += stepWithRheology(fPerf, rsPerf, rArr, T(1.0 / 60.0), 15, T(1e-4), addr pool8)
  let ms = float(inNanoseconds(getMonoTime() - t0)) / 1e6 / 10.0
  when defined(nimAllocStats):
    let st1 = getAllocStats()
    let dst = st1 - st0
    echo &"  N=8192 T=8: {ms:.2f} ms/frame (avgPcg={float(totIt)/10.0:.1f}), stats={dst}"
  else:
    echo &"  N=8192 T=8: {ms:.2f} ms/frame (avgPcg={float(totIt)/10.0:.1f})"
  pool8.shutdown()

when isMainModule:
  runTest1MomentumAndRotation[float64]("f64")
  runTest1MomentumAndRotation[float32]("f32")
  runTest2InclinedPlaneBingham[float64]("f64")
  runTest2InclinedPlaneBingham[float32]("f32")
  runTest3GranularCollapse[float64]("f64")
  runTest3GranularCollapse[float32]("f32")
  runTest4DeterminismAndPerf[float64]("f64")
  runTest4DeterminismAndPerf[float32]("f32")
