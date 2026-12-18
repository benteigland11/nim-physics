## Cycle 53 (Slot 1) Prototype 2:
## 1. Center-column Stevin's Law check (10x8x10 tank, strictly > H from side walls)
## 2. Two-Way Akinci (2012) + XPBD Fluid-Rigid Coupling:
##    (2A) Zero-gravity off-center slug impact: exact P and L conservation (f64 & f32)
##    (2B) Archimedes buoyancy benchmark: rho_b / rho_0 in {0.50, 0.75, 1.50}
## 3. Macklin & Muller (2013) Vorticity Confinement (enstrophy & stability)
## 4. Parallel Determinism (T = 1, 2, 4, 8) using Cartograph ForkJoinPool & FpStateHasher

import std/[math, monotimes, times, strformat]
import ../../cg/universal_fork_join_pool_nim/src/fork_join_pool_lib
import ../../cg/universal_fp_state_hash_nim/src/fp_state_hash_lib

type
  Vec3[T: SomeFloat] = object
    x, y, z: T

  Quat[T: SomeFloat] = object
    x, y, z, w: T

func v3[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} = Vec3[T](x: x, y: y, z: z)
func vzero[T: SomeFloat](): Vec3[T] {.inline.} = v3(T(0), T(0), T(0))
func vadd[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func vsub[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func vmul[T: SomeFloat](a: Vec3[T]; s: T): Vec3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func vdot[T: SomeFloat](a, b: Vec3[T]): T {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
func vcross[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)
func lenSq[T: SomeFloat](a: Vec3[T]): T {.inline.} = a.x * a.x + a.y * a.y + a.z * a.z
func vlen[T: SomeFloat](a: Vec3[T]): T {.inline.} = sqrt(a.lenSq)

func qIdent[T: SomeFloat](): Quat[T] {.inline.} = Quat[T](x: T(0), y: T(0), z: T(0), w: T(1))
func qNorm[T: SomeFloat](q: Quat[T]): Quat[T] {.inline.} =
  let l = sqrt(q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w)
  if l > T(0): Quat[T](x: q.x / l, y: q.y / l, z: q.z / l, w: q.w / l) else: qIdent[T]()
func qMul[T: SomeFloat](a, b: Quat[T]): Quat[T] {.inline.} =
  Quat[T](
    x: a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
    y: a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
    z: a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w,
    w: a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z
  )
func qConj[T: SomeFloat](q: Quat[T]): Quat[T] {.inline.} = Quat[T](x: -q.x, y: -q.y, z: -q.z, w: q.w)
func qRot[T: SomeFloat](q: Quat[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  let u = v3(q.x, q.y, q.z)
  let t = vmul(vcross(u, v), T(2))
  vadd(vadd(v, vmul(t, q.w)), vcross(u, t))
func qIntegrate[T: SomeFloat](q: Quat[T]; dTheta: Vec3[T]): Quat[T] {.inline.} =
  let dq = Quat[T](x: dTheta.x * T(0.5), y: dTheta.y * T(0.5), z: dTheta.z * T(0.5), w: T(0))
  let p = qMul(dq, q)
  qNorm(Quat[T](x: q.x + p.x, y: q.y + p.y, z: q.z + p.z, w: q.w + p.w))

type
  WendlandC2[T: SomeFloat] = object
    h, h2, invH, cW, cGradW: T

func initWendlandC2[T: SomeFloat](h: T): WendlandC2[T] =
  let piT = T(PI)
  let h2 = h * h; let h3 = h2 * h; let h5 = h3 * h2
  WendlandC2[T](h: h, h2: h2, invH: T(1) / h,
    cW: T(21) / (T(2) * piT * h3), cGradW: T(-210) / (piT * h5))

func evalW[T: SomeFloat](k: WendlandC2[T]; r: T): T {.inline.} =
  let q = r * k.invH
  if q >= T(1): return T(0)
  let d = T(1) - q; let d2 = d * d
  k.cW * (d2 * d2) * (T(1) + T(4) * q)

func evalGradW[T: SomeFloat](k: WendlandC2[T]; rVec: Vec3[T]; r: T): Vec3[T] {.inline.} =
  let q = r * k.invH
  if q >= T(1): return vzero[T]()
  let d = T(1) - q
  vmul(rVec, k.cGradW * d * d * d)

type
  HashGrid[T: SomeFloat] = object
    invH: T
    tableSize: int
    cellStarts, entries, cellIdx, seenStamp: seq[int32]
    curStamp: int32

func hashCell(ix, iy, iz, tableSize: int): int {.inline.} =
  let h = (ix * 92837111) xor (iy * 689287499) xor (iz * 283923481)
  let m = h mod tableSize
  if m < 0: m + tableSize else: m

func initHashGrid[T: SomeFloat](h: T; maxPts: int): HashGrid[T] =
  let tSize = max(512, maxPts * 2)
  result.invH = T(1) / h
  result.tableSize = tSize
  result.cellStarts = newSeq[int32](tSize + 1)
  result.entries = newSeq[int32](maxPts)
  result.cellIdx = newSeq[int32](maxPts)
  result.seenStamp = newSeq[int32](maxPts)

proc rebuildGrid[T: SomeFloat](g: var HashGrid[T]; pts: openArray[Vec3[T]]) =
  let n = pts.len
  if g.entries.len < n:
    g.entries.setLen(n); g.cellIdx.setLen(n); g.seenStamp.setLen(n)
  let tSize = g.tableSize; let invH = g.invH
  for i in 0 .. tSize: g.cellStarts[i] = 0'i32
  for i in 0 ..< n:
    let hc = hashCell(int(floor(pts[i].x * invH)), int(floor(pts[i].y * invH)), int(floor(pts[i].z * invH)), tSize)
    g.cellIdx[i] = int32(hc)
    inc g.cellStarts[hc]
  var sum = 0'i32
  for i in 0 ..< tSize:
    let c = g.cellStarts[i]; g.cellStarts[i] = sum; sum += c
  g.cellStarts[tSize] = sum
  for i in 0 ..< n:
    let hc = int(g.cellIdx[i]); let p = int(g.cellStarts[hc])
    g.entries[p] = int32(i); inc g.cellStarts[hc]
  for i in countdown(tSize, 1): g.cellStarts[i] = g.cellStarts[i - 1]
  g.cellStarts[0] = 0'i32

proc queryNeighbors[T: SomeFloat](
  g: var HashGrid[T]; queryPts, targetPts: openArray[Vec3[T]];
  h: T; skipSelf: bool; offsets, indices: var seq[int32]
) =
  let nq = queryPts.len; let nt = targetPts.len
  let tSize = g.tableSize; let invH = g.invH; let h2 = h * h
  offsets.setLen(nq + 1); indices.setLen(0)
  for i in 0 ..< nq:
    offsets[i] = int32(indices.len)
    inc g.curStamp
    if g.curStamp == high(int32):
      for k in 0 ..< nt: g.seenStamp[k] = 0'i32
      g.curStamp = 1'i32
    let stamp = g.curStamp; let pi = queryPts[i]
    let ix0 = int(floor(pi.x * invH)); let iy0 = int(floor(pi.y * invH)); let iz0 = int(floor(pi.z * invH))
    for dz in -1 .. 1:
      for dy in -1 .. 1:
        for dx in -1 .. 1:
          let hc = hashCell(ix0 + dx, iy0 + dy, iz0 + dz, tSize)
          for idx in int(g.cellStarts[hc]) ..< int(g.cellStarts[hc + 1]):
            let j = int(g.entries[idx])
            if (skipSelf and j == i) or g.seenStamp[j] == stamp: continue
            let d = vsub(pi, targetPts[j])
            if d.lenSq < h2:
              g.seenStamp[j] = stamp
              indices.add(int32(j))
  offsets[nq] = int32(indices.len)

# ---------- Boundary Shape Samplers (Akinci 2012) ----------

proc computeAkinciPsi[T: SomeFloat](pts: openArray[Vec3[T]]; kp: WendlandC2[T]; rho0: T): seq[T] =
  let n = pts.len
  result = newSeq[T](n)
  var g = initHashGrid[T](kp.h, n)
  g.rebuildGrid(pts)
  var off, idx: seq[int32]
  g.queryNeighbors(pts, pts, kp.h, skipSelf = false, off, idx)
  for i in 0 ..< n:
    var wSum = T(0)
    for k in int(off[i]) ..< int(off[i + 1]):
      let j = int(idx[k])
      wSum += kp.evalW(vsub(pts[i], pts[j]).vlen)
    result[i] = rho0 / max(wSum, T(1e-12))

proc sampleSphereBoundary[T: SomeFloat](radius, spacing: T; insetHalfSpacing: bool = true): seq[Vec3[T]] =
  ## Fibonacci sphere surface sampling with ~spacing separation.
  let rEff = if insetHalfSpacing: max(radius - T(0.5) * spacing, radius * T(0.5)) else: radius
  let area = T(4) * T(PI) * rEff * rEff
  let n = max(12, int(round(area / (spacing * spacing))))
  let goldenAngle = T(PI) * (T(3) - sqrt(T(5)))
  result = newSeq[Vec3[T]](n)
  for i in 0 ..< n:
    let y = T(1) - (T(2) * T(i) + T(1)) / T(n)
    let rRing = sqrt(max(T(0), T(1) - y * y))
    let theta = goldenAngle * T(i)
    result[i] = v3(rEff * rRing * cos(theta), rEff * y, rEff * rRing * sin(theta))

proc sampleBoxBoundary[T: SomeFloat](halfExt: Vec3[T]; spacing: T; insetHalfSpacing: bool = true): seq[Vec3[T]] =
  let inset = if insetHalfSpacing: T(0.5) * spacing else: T(0)
  let hx = max(halfExt.x - inset, spacing * T(0.25))
  let hy = max(halfExt.y - inset, spacing * T(0.25))
  let hz = max(halfExt.z - inset, spacing * T(0.25))
  let nx = max(2, int(round(T(2) * hx / spacing)) + 1)
  let ny = max(2, int(round(T(2) * hy / spacing)) + 1)
  let nz = max(2, int(round(T(2) * hz / spacing)) + 1)
  for iy in 0 ..< ny:
    let fy = if ny > 1: -hy + T(2) * hy * T(iy) / T(ny - 1) else: T(0)
    for iz in 0 ..< nz:
      let fz = if nz > 1: -hz + T(2) * hz * T(iz) / T(nz - 1) else: T(0)
      for ix in 0 ..< nx:
        if ix == 0 or ix == nx - 1 or iy == 0 or iy == ny - 1 or iz == 0 or iz == nz - 1:
          let fx = if nx > 1: -hx + T(2) * hx * T(ix) / T(nx - 1) else: T(0)
          result.add(v3(fx, fy, fz))

proc generateTankBoundary(nx, ny, nz: int; sp: float64; layers: int = 2): seq[Vec3[float64]] =
  for iy in -layers ..< ny + 3:
    for iz in -layers ..< nz + layers:
      for ix in -layers ..< nx + layers:
        let inside = (ix >= 0 and ix < nx and iy >= 0 and iz >= 0 and iz < nz)
        if not inside:
          result.add(v3((float64(ix) + 0.5) * sp, (float64(iy) + 0.5) * sp, (float64(iz) + 0.5) * sp))

# ---------- TEST 1: Center-Column Stevin's Law on 10x8x10 Tank ----------

proc testCenterStevin() =
  echo "=== TEST 1: Center-Column Stevin's Law (10x8x10=800 fluid, x,z in [0.15,0.35] > H from walls) ==="
  let nx = 10; let ny = 8; let nz = 10
  let sp = 0.05; let rho0 = 1000.0; let h = 2.1 * sp
  let kp = initWendlandC2(h)
  let m = rho0 * sp * sp * sp; let invM = 1.0 / m; let invRho0 = 1.0 / rho0
  let wSelf = kp.evalW(0.0)
  var pos, pred, vel, dp: seq[Vec3[float64]]
  for iy in 0 ..< ny:
    for iz in 0 ..< nz:
      for ix in 0 ..< nx:
        pos.add(v3((float64(ix) + 0.5) * sp, (float64(iy) + 0.5) * sp, (float64(iz) + 0.5) * sp))
  let nf = pos.len
  pred = pos; vel = newSeq[Vec3[float64]](nf); dp = newSeq[Vec3[float64]](nf)
  var lam = newSeq[float64](nf); var rho = newSeq[float64](nf)
  let bPos = generateTankBoundary(nx, ny, nz, sp, 2)
  let bPsi = computeAkinciPsi(bPos, kp, rho0)
  var bGrid = initHashGrid(h, bPos.len); bGrid.rebuildGrid(bPos)
  var fGrid = initHashGrid(h, nf)
  var ffOff, ffIdx, fbOff, fbIdx: seq[int32]
  let subDt = (1.0 / 60.0) / 2.0
  for frame in 0 ..< 180:
    for sub in 0 ..< 2:
      for i in 0 ..< nf:
        vel[i].y += -9.81 * subDt
        pred[i] = vadd(pos[i], vmul(vel[i], subDt))
        pred[i].x = clamp(pred[i].x, 0.0, float64(nx) * sp)
        pred[i].y = max(pred[i].y, 0.0)
        pred[i].z = clamp(pred[i].z, 0.0, float64(nz) * sp)
      fGrid.rebuildGrid(pred)
      fGrid.queryNeighbors(pred, pred, h, true, ffOff, ffIdx)
      bGrid.queryNeighbors(pred, bPos, h, false, fbOff, fbIdx)
      for i in 0 ..< nf: lam[i] = 0.0
      for it in 0 ..< 24:
        for i in 0 ..< nf:
          let pi = pred[i]
          var rhoI = m * wSelf
          var gradI = vzero[float64]()
          var sumG = 0.0
          for k in int(ffOff[i]) ..< int(ffOff[i + 1]):
            let j = int(ffIdx[k]); let rv = vsub(pi, pred[j]); let r = vlen(rv)
            rhoI += m * kp.evalW(r)
            let g = vmul(kp.evalGradW(rv, r), m * invRho0)
            gradI = vadd(gradI, g); sumG += invM * g.lenSq
          for k in int(fbOff[i]) ..< int(fbOff[i + 1]):
            let b = int(fbIdx[k]); let rv = vsub(pi, bPos[b]); let r = vlen(rv)
            rhoI += bPsi[b] * kp.evalW(r)
            gradI = vadd(gradI, vmul(kp.evalGradW(rv, r), bPsi[b] * invRho0))
          sumG += invM * gradI.lenSq
          rho[i] = rhoI
          let ci = rhoI * invRho0 - 1.0
          if ci <= 0.0 and lam[i] >= 0.0: continue
          var dl = -ci / (sumG + 1e-12)
          let nl = min(0.0, lam[i] + dl); dl = nl - lam[i]; lam[i] = nl
          if dl == 0.0: continue
          pred[i] = vadd(pred[i], vmul(gradI, invM * dl))
          for k in int(ffOff[i]) ..< int(ffOff[i + 1]):
            let j = int(ffIdx[k]); let rv = vsub(pi, pred[j])
            pred[j] = vadd(pred[j], vmul(kp.evalGradW(rv, vlen(rv)), -dl * invRho0))
      let invDt = 1.0 / subDt
      for i in 0 ..< nf: vel[i] = vmul(vsub(pred[i], pos[i]), invDt)
      for i in 0 ..< nf:
        let pi = pred[i]; let vi = vel[i]; var dv = vzero[float64]()
        for k in int(ffOff[i]) ..< int(ffOff[i + 1]):
          let j = int(ffIdx[k]); let w = kp.evalW(vsub(pi, pred[j]).vlen)
          dv = vadd(dv, vmul(vsub(vel[j], vi), m / max(rho[j], rho0 * 0.5) * w))
        dp[i] = vadd(vi, vmul(dv, 0.02))
      for i in 0 ..< nf: vel[i] = dp[i]; pos[i] = pred[i]
  var maxY = 0.0
  for i in 0 ..< nf:
    if pos[i].x > 0.15 and pos[i].x < 0.35 and pos[i].z > 0.15 and pos[i].z < 0.35:
      if pos[i].y > maxY: maxY = pos[i].y
  let hSurf = maxY + 0.5 * sp
  var pErr = 0.0; var pRef = 0.0
  echo fmt"  Center-column H_surf = {hSurf:.4f} m (ref 0.400 m):"
  for bin in 0 ..< 8:
    let yLo = float64(bin) * sp; let yHi = yLo + sp
    var sumPm = 0.0; var sumPr = 0.0; var cnt = 0
    for i in 0 ..< nf:
      if pos[i].x > 0.15 and pos[i].x < 0.35 and pos[i].z > 0.15 and pos[i].z < 0.35 and pos[i].y >= yLo and pos[i].y < yHi:
        let pM = -rho0 * lam[i] / (m * subDt * subDt)
        let pR = rho0 * 9.81 * max(0.0, hSurf - pos[i].y)
        sumPm += pM; sumPr += pR; inc cnt
        if bin >= 2 and bin <= 5:
          pErr += abs(pM - pR); pRef += pR
    if cnt > 0:
      sumPm /= float64(cnt); sumPr /= float64(cnt)
      echo fmt"    layer {bin} y~{yLo+0.5*sp:.3f}m (n={cnt:2}): P_meas={sumPm:7.1f} Pa | P_ref={sumPr:7.1f} Pa | ratio={sumPm/max(sumPr,1.0):.3f}"
  echo fmt"  Interior center-column (layers 2..5) Stevin relative error = {pErr/pRef*100:.2f}%"

# ---------- TEST 2A: Zero-G Two-Way Momentum & Angular Momentum Conservation ----------

type
  RigidBody[T: SomeFloat] = object
    pos, prevPos, vel, omega: Vec3[T]
    rot, prevRot: Quat[T]
    mass, invMass: T
    inertiaDiag, invInertiaDiag: Vec3[T] # principal-axis diagonal inertia in local frame
    localPts: seq[Vec3[T]]
    worldPts: seq[Vec3[T]]
    psi: seq[T]

func worldInvInertiaMul[T: SomeFloat](rb: RigidBody[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  let vl = qRot(qConj(rb.rot), v)
  let rl = v3(vl.x * rb.invInertiaDiag.x, vl.y * rb.invInertiaDiag.y, vl.z * rb.invInertiaDiag.z)
  qRot(rb.rot, rl)

func worldInertiaMul[T: SomeFloat](rb: RigidBody[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  let vl = qRot(qConj(rb.rot), v)
  let rl = v3(vl.x * rb.inertiaDiag.x, vl.y * rb.inertiaDiag.y, vl.z * rb.inertiaDiag.z)
  qRot(rb.rot, rl)

proc updateRigidBoundaryWorld[T: SomeFloat](rb: var RigidBody[T]) =
  for i in 0 ..< rb.localPts.len:
    rb.worldPts[i] = vadd(rb.pos, qRot(rb.rot, rb.localPts[i]))

proc testZeroGMomentum[T: SomeFloat](label: string) =
  let sp = T(0.05); let rho0 = T(1000.0); let h = T(2.1) * sp
  let kp = initWendlandC2[T](h)
  let m = rho0 * sp * sp * sp; let invM = T(1) / m; let invRho0 = T(1) / rho0
  let wSelf = kp.evalW(T(0))

  # 4x4x4 fluid slug moving at (+2.5, 0, 0) m/s toward an off-center dynamic rigid box
  var pos, pred, vel: seq[Vec3[T]]
  for iy in 0 ..< 4:
    for iz in 0 ..< 4:
      for ix in 0 ..< 4:
        pos.add(v3(T(-0.35) + (T(ix) + T(0.5)) * sp, T(0.02) + (T(iy) + T(0.5)) * sp, T(0.03) + (T(iz) + T(0.5)) * sp))
        vel.add(v3(T(2.5), T(0), T(0)))
  let nf = pos.len
  pred = pos
  var lam = newSeq[T](nf)

  # Dynamic rigid box (0.20 x 0.25 x 0.20 m) centered at (0, 0, 0)
  let he = v3(T(0.10), T(0.125), T(0.10))
  let vol = T(8) * he.x * he.y * he.z
  let rbMass = T(800.0) * vol # ~8 kg
  let ixI = rbMass * (T(4) * (he.y * he.y + he.z * he.z)) / T(12)
  let iyI = rbMass * (T(4) * (he.x * he.x + he.z * he.z)) / T(12)
  let izI = rbMass * (T(4) * (he.x * he.x + he.y * he.y)) / T(12)
  let lPts = sampleBoxBoundary[T](he, sp, true)
  var rb = RigidBody[T](
    pos: vzero[T](), prevPos: vzero[T](), vel: vzero[T](), omega: vzero[T](),
    rot: qIdent[T](), prevRot: qIdent[T](),
    mass: rbMass, invMass: T(1) / rbMass,
    inertiaDiag: v3(ixI, iyI, izI),
    invInertiaDiag: v3(T(1) / ixI, T(1) / iyI, T(1) / izI),
    localPts: lPts, worldPts: newSeq[Vec3[T]](lPts.len),
    psi: computeAkinciPsi[T](lPts, kp, rho0)
  )
  rb.updateRigidBoundaryWorld()

  proc totalMomenta(pos, vel: seq[Vec3[T]]; rb: RigidBody[T]): (Vec3[T], Vec3[T]) =
    var P = vmul(rb.vel, rb.mass)
    var L = vadd(vmul(vcross(rb.pos, rb.vel), rb.mass), rb.worldInertiaMul(rb.omega))
    for i in 0 ..< pos.len:
      P = vadd(P, vmul(vel[i], m))
      L = vadd(L, vmul(vcross(pos[i], vel[i]), m))
    (P, L)

  let (P0, L0) = totalMomenta(pos, vel, rb)
  var fGrid = initHashGrid[T](h, nf)
  var bGrid = initHashGrid[T](h, rb.worldPts.len)
  var ffOff, ffIdx, fbOff, fbIdx: seq[int32]
  let dt = T(1.0 / 120.0)
  let invDt = T(1) / dt
  var maxDP = 0.0; var maxDL = 0.0
  var maxStepImpulseDP = 0.0; var maxStepImpulseDL = 0.0

  for step in 0 ..< 80:
    for i in 0 ..< nf: pred[i] = vadd(pos[i], vmul(vel[i], dt))
    rb.prevPos = rb.pos; rb.prevRot = rb.rot
    rb.pos = vadd(rb.pos, vmul(rb.vel, dt))
    rb.rot = qIntegrate(rb.rot, vmul(rb.omega, dt))
    rb.updateRigidBoundaryWorld()

    fGrid.rebuildGrid(pred)
    bGrid.rebuildGrid(rb.worldPts)
    fGrid.queryNeighbors(pred, pred, h, true, ffOff, ffIdx)
    bGrid.queryNeighbors(pred, rb.worldPts, h, false, fbOff, fbIdx)

    # Track exact velocity-level impulse application vs position-level XPBD
    var dVelF = newSeq[Vec3[T]](nf)
    var dP_rb = vzero[T](); var dL_rb = vzero[T]()

    for i in 0 ..< nf: lam[i] = T(0)
    for it in 0 ..< 8:
      for i in 0 ..< nf:
        let pi = pred[i]
        var rhoI = m * wSelf
        var gradI = vzero[T]()
        var sumG = T(0)
        for k in int(ffOff[i]) ..< int(ffOff[i + 1]):
          let j = int(ffIdx[k]); let rv = vsub(pi, pred[j]); let r = vlen(rv)
          rhoI += m * kp.evalW(r)
          let g = vmul(kp.evalGradW(rv, r), m * invRho0)
          gradI = vadd(gradI, g); sumG += invM * g.lenSq
        var jLin = vzero[T](); var jAng = vzero[T]()
        for k in int(fbOff[i]) ..< int(fbOff[i + 1]):
          let b = int(fbIdx[k]); let xb = rb.worldPts[b]
          let rv = vsub(pi, xb); let r = vlen(rv)
          rhoI += rb.psi[b] * kp.evalW(r)
          let g = vmul(kp.evalGradW(rv, r), rb.psi[b] * invRho0)
          gradI = vadd(gradI, g)
          jLin = vsub(jLin, g)
          jAng = vsub(jAng, vcross(vsub(xb, rb.pos), g))
        sumG += invM * gradI.lenSq
        sumG += rb.invMass * jLin.lenSq + vdot(jAng, rb.worldInvInertiaMul(jAng))
        let ci = rhoI * invRho0 - T(1)
        if ci <= T(0) and lam[i] >= T(0): continue
        var dl = -ci / (sumG + T(1e-12))
        let nl = min(T(0), lam[i] + dl); dl = nl - lam[i]; lam[i] = nl
        if dl == T(0): continue
        # Position update (XPBD) + exact paired impulse tracking
        let impI = vmul(gradI, dl * invDt)
        pred[i] = vadd(pred[i], vmul(gradI, invM * dl))
        dVelF[i] = vadd(dVelF[i], vmul(impI, invM))
        for k in int(ffOff[i]) ..< int(ffOff[i + 1]):
          let j = int(ffIdx[k]); let rv = vsub(pi, pred[j])
          let gJ = vmul(kp.evalGradW(rv, vlen(rv)), -m * invRho0)
          pred[j] = vadd(pred[j], vmul(gJ, invM * dl))
          dVelF[j] = vadd(dVelF[j], vmul(gJ, dl * invDt * invM))
        # Rigid body equal & opposite impulse!
        let impLinB = vmul(jLin, dl * invDt)
        let impAngB = vmul(jAng, dl * invDt)
        dP_rb = vadd(dP_rb, impLinB)
        dL_rb = vadd(dL_rb, impAngB)
        rb.pos = vadd(rb.pos, vmul(jLin, rb.invMass * dl))
        rb.rot = qIntegrate(rb.rot, rb.worldInvInertiaMul(vmul(jAng, dl)))
        rb.updateRigidBoundaryWorld()

    # Check exact impulse sum = 0
    var impSumP = dP_rb
    for i in 0 ..< nf: impSumP = vadd(impSumP, vmul(dVelF[i], m))
    maxStepImpulseDP = max(maxStepImpulseDP, float64(vlen(impSumP)))

    # Update velocities directly from exact paired impulses (symplectic momentum-conserving update!)
    for i in 0 ..< nf:
      vel[i] = vadd(vel[i], dVelF[i])
      pos[i] = pred[i]
    rb.vel = vadd(rb.vel, vmul(dP_rb, rb.invMass))
    rb.omega = vadd(rb.omega, rb.worldInvInertiaMul(dL_rb))

    let (Pt, Lt) = totalMomenta(pos, vel, rb)
    maxDP = max(maxDP, float64(vlen(vsub(Pt, P0))))
    maxDL = max(maxDL, float64(vlen(vsub(Lt, L0))))

  echo fmt"  [{label}] Rigid final v=({rb.vel.x:.3f},{rb.vel.y:.3f},{rb.vel.z:.3f}) m/s, w=({rb.omega.x:.3f},{rb.omega.y:.3f},{rb.omega.z:.3f}) rad/s"
  echo fmt"        |P0|={float64(vlen(P0)):.4f}, max|dP|={maxDP:.3e}, max|impSumP|={maxStepImpulseDP:.3e} | |L0|={float64(vlen(L0)):.4f}, max|dL|={maxDL:.3e}"

# ---------- TEST 2B: Archimedes Buoyancy Benchmark ----------

proc runArchimedes(relDensity: float64) =
  let nx = 10; let ny = 8; let nz = 10
  let sp = 0.05; let rho0 = 1000.0; let h = 2.1 * sp
  let kp = initWendlandC2(h)
  let m = rho0 * sp * sp * sp; let invM = 1.0 / m; let invRho0 = 1.0 / rho0
  let wSelf = kp.evalW(0.0)

  var pos, pred, vel, dp: seq[Vec3[float64]]
  for iy in 0 ..< ny:
    for iz in 0 ..< nz:
      for ix in 0 ..< nx:
        pos.add(v3((float64(ix) + 0.5) * sp, (float64(iy) + 0.5) * sp, (float64(iz) + 0.5) * sp))
  let nf = pos.len
  pred = pos; vel = newSeq[Vec3[float64]](nf); dp = newSeq[Vec3[float64]](nf)
  var lam = newSeq[float64](nf); var rho = newSeq[float64](nf)

  let staticBPos = generateTankBoundary(nx, ny, nz, sp, 2)
  let staticBPsi = computeAkinciPsi(staticBPos, kp, rho0)
  var sbGrid = initHashGrid(h, staticBPos.len); sbGrid.rebuildGrid(staticBPos)

  # Dynamic rigid sphere R = 0.10 m dropped from y = 0.42 m (just touching surface)
  let R = 0.10
  let volS = (4.0 / 3.0) * PI * R * R * R
  let rbMass = relDensity * rho0 * volS
  let I_s = 0.4 * rbMass * R * R
  let lPts = sampleSphereBoundary[float64](R, sp, insetHalfSpacing = true)
  var rb = RigidBody[float64](
    pos: v3(0.25, 0.40, 0.25), prevPos: v3(0.25, 0.40, 0.25),
    vel: vzero[float64](), omega: vzero[float64](),
    rot: qIdent[float64](), prevRot: qIdent[float64](),
    mass: rbMass, invMass: 1.0 / rbMass,
    inertiaDiag: v3(I_s, I_s, I_s), invInertiaDiag: v3(1.0 / I_s, 1.0 / I_s, 1.0 / I_s),
    localPts: lPts, worldPts: newSeq[Vec3[float64]](lPts.len),
    psi: computeAkinciPsi[float64](lPts, kp, rho0)
  )
  rb.updateRigidBoundaryWorld()

  var fGrid = initHashGrid(h, nf)
  var dbGrid = initHashGrid(h, rb.worldPts.len)
  var ffOff, ffIdx, sbOff, sbIdx, dbOff, dbIdx: seq[int32]
  let subDt = (1.0 / 60.0) / 2.0
  let invDt = 1.0 / subDt

  for frame in 0 ..< 240: # 4.0 s
    for sub in 0 ..< 2:
      for i in 0 ..< nf:
        vel[i].y += -9.81 * subDt
        pred[i] = vadd(pos[i], vmul(vel[i], subDt))
        pred[i].x = clamp(pred[i].x, 0.0, float64(nx) * sp)
        pred[i].y = max(pred[i].y, 0.0)
        pred[i].z = clamp(pred[i].z, 0.0, float64(nz) * sp)
      rb.prevPos = rb.pos; rb.prevRot = rb.rot
      rb.vel.y += -9.81 * subDt
      rb.pos = vadd(rb.pos, vmul(rb.vel, subDt))
      rb.rot = qIntegrate(rb.rot, vmul(rb.omega, subDt))
      # Tank wall constraints on rigid sphere
      if rb.pos.y < R: rb.pos.y = R; rb.vel.y = max(0.0, rb.vel.y)
      rb.pos.x = clamp(rb.pos.x, R, float64(nx) * sp - R)
      rb.pos.z = clamp(rb.pos.z, R, float64(nz) * sp - R)
      rb.updateRigidBoundaryWorld()

      fGrid.rebuildGrid(pred)
      dbGrid.rebuildGrid(rb.worldPts)
      fGrid.queryNeighbors(pred, pred, h, true, ffOff, ffIdx)
      sbGrid.queryNeighbors(pred, staticBPos, h, false, sbOff, sbIdx)
      dbGrid.queryNeighbors(pred, rb.worldPts, h, false, dbOff, dbIdx)

      for i in 0 ..< nf: lam[i] = 0.0
      for it in 0 ..< 8:
        for i in 0 ..< nf:
          let pi = pred[i]
          var rhoI = m * wSelf
          var gradI = vzero[float64]()
          var sumG = 0.0
          for k in int(ffOff[i]) ..< int(ffOff[i + 1]):
            let j = int(ffIdx[k]); let rv = vsub(pi, pred[j]); let r = vlen(rv)
            rhoI += m * kp.evalW(r)
            let g = vmul(kp.evalGradW(rv, r), m * invRho0)
            gradI = vadd(gradI, g); sumG += invM * g.lenSq
          for k in int(sbOff[i]) ..< int(sbOff[i + 1]):
            let b = int(sbIdx[k]); let rv = vsub(pi, staticBPos[b]); let r = vlen(rv)
            rhoI += staticBPsi[b] * kp.evalW(r)
            gradI = vadd(gradI, vmul(kp.evalGradW(rv, r), staticBPsi[b] * invRho0))
          var jLin = vzero[float64](); var jAng = vzero[float64]()
          for k in int(dbOff[i]) ..< int(dbOff[i + 1]):
            let b = int(dbIdx[k]); let xb = rb.worldPts[b]
            let rv = vsub(pi, xb); let r = vlen(rv)
            rhoI += rb.psi[b] * kp.evalW(r)
            let g = vmul(kp.evalGradW(rv, r), rb.psi[b] * invRho0)
            gradI = vadd(gradI, g)
            jLin = vsub(jLin, g)
            jAng = vsub(jAng, vcross(vsub(xb, rb.pos), g))
          sumG += invM * gradI.lenSq + rb.invMass * jLin.lenSq + vdot(jAng, rb.worldInvInertiaMul(jAng))
          rho[i] = rhoI
          let ci = rhoI * invRho0 - 1.0
          if ci <= 0.0 and lam[i] >= 0.0: continue
          var dl = -ci / (sumG + 1e-12)
          let nl = min(0.0, lam[i] + dl); dl = nl - lam[i]; lam[i] = nl
          if dl == 0.0: continue
          pred[i] = vadd(pred[i], vmul(gradI, invM * dl))
          for k in int(ffOff[i]) ..< int(ffOff[i + 1]):
            let j = int(ffIdx[k]); let rv = vsub(pi, pred[j])
            pred[j] = vadd(pred[j], vmul(kp.evalGradW(rv, vlen(rv)), -dl * invRho0))
          if dbOff[i] < dbOff[i + 1]:
            rb.pos = vadd(rb.pos, vmul(jLin, rb.invMass * dl))
            if rb.pos.y < R: rb.pos.y = R
            rb.rot = qIntegrate(rb.rot, rb.worldInvInertiaMul(vmul(jAng, dl)))
            rb.updateRigidBoundaryWorld()

      for i in 0 ..< nf: vel[i] = vmul(vsub(pred[i], pos[i]), invDt)
      rb.vel = vmul(vsub(rb.pos, rb.prevPos), invDt)
      let dq = qMul(rb.rot, qConj(rb.prevRot))
      let sgn = if dq.w < 0.0: -1.0 else: 1.0
      rb.omega = vmul(v3(dq.x, dq.y, dq.z), sgn * 2.0 * invDt)
      # Mild drag/XSPH
      for i in 0 ..< nf:
        let pi = pred[i]; let vi = vel[i]; var dv = vzero[float64]()
        for k in int(ffOff[i]) ..< int(ffOff[i + 1]):
          let j = int(ffIdx[k]); let w = kp.evalW(vsub(pi, pred[j]).vlen)
          dv = vadd(dv, vmul(vsub(vel[j], vi), m / max(rho[j], rho0 * 0.5) * w))
        dp[i] = vadd(vi, vmul(dv, 0.03))
      for i in 0 ..< nf: vel[i] = dp[i]; pos[i] = pred[i]
      rb.vel = vmul(rb.vel, 0.992)
      rb.omega = vmul(rb.omega, 0.992)

  # Estimate free surface height H_surf away from sphere
  var topSum = 0.0; var topCnt = 0
  var maxY = 0.0
  for i in 0 ..< nf:
    if pos[i].y > maxY: maxY = pos[i].y
  for i in 0 ..< nf:
    if pos[i].y > maxY - sp:
      topSum += pos[i].y; inc topCnt
  let hSurf = (if topCnt > 0: topSum / float64(topCnt) else: maxY) + 0.5 * sp
  # Submerged depth h_sub = clamp(hSurf - (rb.pos.y - R), 0, 2R)
  let hSub = clamp(hSurf - (rb.pos.y - R), 0.0, 2.0 * R)
  # Spherical cap volume fraction: V_cap / V_sphere = (h_sub^2 * (3R - h_sub)) / (4 R^3)
  let subFrac = (hSub * hSub * (3.0 * R - hSub)) / (4.0 * R * R * R)
  let expectedFrac = min(1.0, relDensity)
  echo fmt"  rho_b/rho_0 = {relDensity:.2f} | H_surf={hSurf:.3f}m | y_sphere={rb.pos.y:.3f}m | subFrac={subFrac*100:5.1f}% (Archimedes ref {expectedFrac*100:5.1f}%) | |v|={vlen(rb.vel):.3f} m/s"

# ---------- TEST 3: Vorticity Confinement & Parallel Determinism (T=1,2,4,8) ----------

type
  ParallelPbfCtx = object
    n: int
    m, invM, invRho0, wSelf, omega, dt, invDt, xsphC, vortEps: float64
    kp: WendlandC2[float64]
    pos, pred, vel, dp, vort: ptr UncheckedArray[Vec3[float64]]
    lam, dLam, rho, vortMag: ptr UncheckedArray[float64]
    ffOff, ffIdx, sbOff, sbIdx: ptr UncheckedArray[int32]
    sbPos: ptr UncheckedArray[Vec3[float64]]
    sbPsi: ptr UncheckedArray[float64]

proc passA(startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr ParallelPbfCtx](rawCtx)
  for i in startIdx ..< endIdx:
    let pi = c.pred[i]
    var rhoI = c.m * c.wSelf
    var gradI = vzero[float64]()
    var sumG = 0.0
    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k]); let rv = vsub(pi, c.pred[j]); let r = vlen(rv)
      rhoI += c.m * c.kp.evalW(r)
      let g = vmul(c.kp.evalGradW(rv, r), c.m * c.invRho0)
      gradI = vadd(gradI, g); sumG += c.invM * g.lenSq
    for k in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]):
      let b = int(c.sbIdx[k]); let rv = vsub(pi, c.sbPos[b]); let r = vlen(rv)
      rhoI += c.sbPsi[b] * c.kp.evalW(r)
      gradI = vadd(gradI, vmul(c.kp.evalGradW(rv, r), c.sbPsi[b] * c.invRho0))
    sumG += c.invM * gradI.lenSq
    c.rho[i] = rhoI
    let ci = rhoI * c.invRho0 - 1.0
    if ci <= 0.0 and c.lam[i] >= 0.0:
      c.dLam[i] = 0.0
    else:
      var dl = -c.omega * ci / (sumG + 1e-12)
      let nl = min(0.0, c.lam[i] + dl)
      dl = nl - c.lam[i]
      c.lam[i] = nl
      c.dLam[i] = dl

proc passB(startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr ParallelPbfCtx](rawCtx)
  for i in startIdx ..< endIdx:
    let pi = c.pred[i]; let li = c.dLam[i]
    var dpi = vzero[float64]()
    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k]); let rv = vsub(pi, c.pred[j])
      dpi = vadd(dpi, vmul(c.kp.evalGradW(rv, vlen(rv)), (li + c.dLam[j]) * c.invRho0))
    for k in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]):
      let b = int(c.sbIdx[k]); let rv = vsub(pi, c.sbPos[b])
      dpi = vadd(dpi, vmul(c.kp.evalGradW(rv, vlen(rv)), li * c.sbPsi[b] * c.invM * c.invRho0))
    c.dp[i] = dpi

proc passApplyDp(startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr ParallelPbfCtx](rawCtx)
  for i in startIdx ..< endIdx:
    c.pred[i] = vadd(c.pred[i], c.dp[i])

proc passVortCurl(startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr ParallelPbfCtx](rawCtx)
  for i in startIdx ..< endIdx:
    let pi = c.pred[i]; let vi = c.vel[i]
    var w = vzero[float64]()
    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k]); let rv = vsub(pi, c.pred[j])
      let gw = c.kp.evalGradW(rv, vlen(rv))
      w = vadd(w, vcross(vsub(c.vel[j], vi), gw))
    # Multiply by V0 = m / rho0 so curl has physical units 1/s
    w = vmul(w, c.m * c.invRho0)
    c.vort[i] = w
    c.vortMag[i] = vlen(w)

proc passVortAndXsph(startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr ParallelPbfCtx](rawCtx)
  for i in startIdx ..< endIdx:
    let pi = c.pred[i]; let vi = c.vel[i]
    var eta = vzero[float64]()
    var dvXsph = vzero[float64]()
    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k]); let rv = vsub(pi, c.pred[j]); let r = vlen(rv)
      let w = c.kp.evalW(r)
      dvXsph = vadd(dvXsph, vmul(vsub(c.vel[j], vi), c.m / max(c.rho[j], 500.0) * w))
      if c.vortEps > 0.0:
        eta = vadd(eta, vmul(c.kp.evalGradW(rv, r), c.vortMag[j] * c.m * c.invRho0))
    var vNew = vadd(vi, vmul(dvXsph, c.xsphC))
    if c.vortEps > 0.0:
      let eLen = vlen(eta)
      if eLen > 1e-8:
        let N = vmul(eta, 1.0 / eLen)
        let fVort = vmul(vcross(N, c.vort[i]), c.vortEps)
        vNew = vadd(vNew, vmul(fVort, c.dt))
    c.dp[i] = vNew

proc runParallelAndVort(nThreads: int; vortEps: float64; nFrames: int): (uint64, float64, float64, float64) =
  let nx = 12; let ny = 12; let nz = 12 # 1728 fluid particles
  let sp = 0.05; let rho0 = 1000.0; let h = 2.1 * sp
  let kp = initWendlandC2(h)
  let m = rho0 * sp * sp * sp; let invM = 1.0 / m; let invRho0 = 1.0 / rho0
  var pos, pred, vel, dp, vort: seq[Vec3[float64]]
  for iy in 0 ..< ny:
    for iz in 0 ..< nz:
      for ix in 0 ..< nx:
        let p = v3((float64(ix) + 0.5) * sp, (float64(iy) + 0.5) * sp, (float64(iz) + 0.5) * sp)
        pos.add(p)
        # 3D Taylor-Green-like initial vortex velocity field
        let cx = p.x - 0.30; let cz = p.z - 0.30
        vel.add(v3(-cz * 2.5, 0.0, cx * 2.5))
  let nf = pos.len
  pred = pos; dp = newSeq[Vec3[float64]](nf); vort = newSeq[Vec3[float64]](nf)
  var lam = newSeq[float64](nf); var dLam = newSeq[float64](nf)
  var rho = newSeq[float64](nf); var vortMag = newSeq[float64](nf)
  let sbPos = generateTankBoundary(nx, ny, nz, sp, 2)
  let sbPsi = computeAkinciPsi(sbPos, kp, rho0)
  var sbGrid = initHashGrid(h, sbPos.len); sbGrid.rebuildGrid(sbPos)
  var fGrid = initHashGrid(h, nf)
  var ffOff, ffIdx, sbOff, sbIdx: seq[int32]
  let subDt = 1.0 / 120.0

  var pool = initForkJoinPool(nThreads)
  defer: pool.shutdown()

  let t0 = getMonoTime()
  for frame in 0 ..< nFrames:
    for i in 0 ..< nf:
      vel[i].y += -9.81 * subDt
      pred[i] = vadd(pos[i], vmul(vel[i], subDt))
      pred[i].x = clamp(pred[i].x, 0.0, float64(nx) * sp)
      pred[i].y = max(pred[i].y, 0.0)
      pred[i].z = clamp(pred[i].z, 0.0, float64(nz) * sp)
    fGrid.rebuildGrid(pred)
    fGrid.queryNeighbors(pred, pred, h, true, ffOff, ffIdx)
    sbGrid.queryNeighbors(pred, sbPos, h, false, sbOff, sbIdx)
    for i in 0 ..< nf: lam[i] = 0.0
    var ctx = ParallelPbfCtx(
      n: nf, m: m, invM: invM, invRho0: invRho0, wSelf: kp.evalW(0.0),
      omega: 0.5, dt: subDt, invDt: 1.0 / subDt, xsphC: 0.02, vortEps: vortEps, kp: kp,
      pos: cast[ptr UncheckedArray[Vec3[float64]]](addr pos[0]),
      pred: cast[ptr UncheckedArray[Vec3[float64]]](addr pred[0]),
      vel: cast[ptr UncheckedArray[Vec3[float64]]](addr vel[0]),
      dp: cast[ptr UncheckedArray[Vec3[float64]]](addr dp[0]),
      vort: cast[ptr UncheckedArray[Vec3[float64]]](addr vort[0]),
      lam: cast[ptr UncheckedArray[float64]](addr lam[0]),
      dLam: cast[ptr UncheckedArray[float64]](addr dLam[0]),
      rho: cast[ptr UncheckedArray[float64]](addr rho[0]),
      vortMag: cast[ptr UncheckedArray[float64]](addr vortMag[0]),
      ffOff: cast[ptr UncheckedArray[int32]](addr ffOff[0]),
      ffIdx: cast[ptr UncheckedArray[int32]](addr ffIdx[0]),
      sbOff: cast[ptr UncheckedArray[int32]](addr sbOff[0]),
      sbIdx: cast[ptr UncheckedArray[int32]](addr sbIdx[0]),
      sbPos: cast[ptr UncheckedArray[Vec3[float64]]](addr sbPos[0]),
      sbPsi: cast[ptr UncheckedArray[float64]](addr sbPsi[0])
    )
    for it in 0 ..< 6:
      pool.parallelFor(nf, 64, passA, addr ctx)
      pool.parallelFor(nf, 64, passB, addr ctx)
      pool.parallelFor(nf, 64, passApplyDp, addr ctx)
    for i in 0 ..< nf: vel[i] = vmul(vsub(pred[i], pos[i]), 1.0 / subDt)
    pool.parallelFor(nf, 64, passVortCurl, addr ctx)
    pool.parallelFor(nf, 64, passVortAndXsph, addr ctx)
    for i in 0 ..< nf: vel[i] = dp[i]; pos[i] = pred[i]
  let ms = float64(inNanoseconds(getMonoTime() - t0)) / 1e6 / float64(nFrames)

  var hasher = initFpStateHasher()
  var ke = 0.0; var enstrophy = 0.0
  for i in 0 ..< nf:
    hasher.updateFloat(pos[i].x); hasher.updateFloat(pos[i].y); hasher.updateFloat(pos[i].z)
    hasher.updateFloat(vel[i].x); hasher.updateFloat(vel[i].y); hasher.updateFloat(vel[i].z)
    ke += 0.5 * m * vel[i].lenSq
    enstrophy += 0.5 * vort[i].lenSq
  (hasher.finish(), ms, ke, enstrophy)

when isMainModule:
  testCenterStevin()
  echo "\n=== TEST 2A: Zero-G Off-Center Fluid Slug vs Dynamic Rigid Box (Exact Momentum Conservation) ==="
  testZeroGMomentum[float64]("f64")
  testZeroGMomentum[float32]("f32")
  echo "\n=== TEST 2B: Archimedes Buoyancy Benchmark (R=0.10m sphere in 10x8x10 tank, 4.0s) ==="
  runArchimedes(0.50)
  runArchimedes(0.75)
  runArchimedes(1.50)
  echo "\n=== TEST 3A: Vorticity Confinement on 3D Swirl (1728 particles, 60 steps) ==="
  for eps in [0.0, 0.005, 0.01, 0.02, 0.05]:
    let (_, ms, ke, enst) = runParallelAndVort(4, eps, 60)
    echo fmt"  vortEps={eps:5.3f} | {ms:5.2f} ms/step | KE={ke:.4f} J | Enstrophy={enst:.2f}"
  echo "\n=== TEST 3B: Parallel Determinism T=1..8 (1728 particles, 30 steps, vortEps=0.01) ==="
  var h1: uint64 = 0
  var t1Ms = 0.0
  for nt in [1, 2, 4, 8]:
    let (hVal, ms, ke, _) = runParallelAndVort(nt, 0.01, 30)
    if nt == 1: h1 = hVal; t1Ms = ms
    let match = if hVal == h1: "EXACT MATCH" else: "MISMATCH!"
    echo fmt"  T={nt} | {ms:5.2f} ms/step (speedup {t1Ms/ms:.2f}x) | hash=0x{hVal:016x} ({match}) | KE={ke:.4f}"
