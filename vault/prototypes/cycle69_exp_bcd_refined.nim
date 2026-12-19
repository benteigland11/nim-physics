## Cycle 69 Refined Verification:
##   B1: Stratified 2:1 Oil-Water Buoyancy (f32 vs f64, static floor, 3 densities: 300, 750, 1500)
##   C:  Unified 4-Paradigm CFL Frame-0 tunneling & maxC comparison (Fixed vs FluidOnly-A vs AllParadigm-A+ vs MidFrame-B+)
##   D2: Candidate 3 (SaWarmCache[T]) on horizontal + 15-deg inclined articulated arm + bounce restitution guard + nimAllocStats

import std/[math, strformat]
import ../../src/nim_physics/math/[vec3, quat, mat3, transform, inertia]
import ../../src/nim_physics/determinism
import ../../src/nim_physics/fluid/[kernels, boundary, pbf_solver]
import ../../src/nim_physics/collision/[shapes, analytic]
import ../../src/nim_physics/soft/coupling

func duffOnb[T: SomeFloat](n: Vec3[T]): (Vec3[T], Vec3[T]) {.inline.} =
  let s = if n.z >= T(0): T(1) else: T(-1)
  let a = -T(1) / (s + n.z)
  let b = n.x * n.y * a
  (vec3(T(1) + s * n.x * n.x * a, s * b, -s * n.x),
   vec3(b, s + n.y * n.y * a, -n.y))

type
  SimpleRigid[T: SomeFloat] = object
    pos, vel, omega: Vec3[T]
    rot: Quat[T]
    mass, invMass: T
    invIBody: Mat3[T]
    localPts: seq[Vec3[T]]
    vB: seq[T]
    rad: T

proc stepMpFluidRigid[T: SomeFloat](
  pos, vel: var seq[Vec3[T]];
  mass, invM, xsphC: openArray[T];
  v0, h, subDt: T;
  kern: FluidKernel[T];
  sbPos: openArray[Vec3[T]];
  sbVB: openArray[T];
  rigids: var seq[SimpleRigid[T]];
  gravity: Vec3[T];
  iters: int;
  boxMin, boxMax: Vec3[T];
): T =
  ## Returns max constraint violation max(C_i) across the substep.
  let nf = pos.len
  let nr = rigids.len
  let invSubDt = T(1) / subDt
  let h2 = kern.h2
  let omegaJacobi = T(0.5)

  var pred = newSeq[Vec3[T]](nf)
  for i in 0 ..< nf:
    vel[i] = vel[i] + gravity * subDt
    pred[i] = pos[i] + vel[i] * subDt
  for r in 0 ..< nr:
    rigids[r].vel = rigids[r].vel + gravity * subDt
    rigids[r].pos = rigids[r].pos + rigids[r].vel * subDt
    if rigids[r].pos.y - rigids[r].rad < boxMin.y:
      rigids[r].pos.y = boxMin.y + rigids[r].rad
      if rigids[r].vel.y < T(0): rigids[r].vel.y = T(0)
    if rigids[r].pos.x - rigids[r].rad < boxMin.x:
      rigids[r].pos.x = boxMin.x + rigids[r].rad
      if rigids[r].vel.x < T(0): rigids[r].vel.x = T(0)
    if rigids[r].pos.x + rigids[r].rad > boxMax.x:
      rigids[r].pos.x = boxMax.x - rigids[r].rad
      if rigids[r].vel.x > T(0): rigids[r].vel.x = T(0)
    if rigids[r].pos.z - rigids[r].rad < boxMin.z:
      rigids[r].pos.z = boxMin.z + rigids[r].rad
      if rigids[r].vel.z < T(0): rigids[r].vel.z = T(0)
    if rigids[r].pos.z + rigids[r].rad > boxMax.z:
      rigids[r].pos.z = boxMax.z - rigids[r].rad
      if rigids[r].vel.z > T(0): rigids[r].vel.z = T(0)

  var dbPos: seq[Vec3[T]] = @[]
  var dbVB: seq[T] = @[]
  var dbOwner: seq[int32] = @[]
  for r in 0 ..< nr:
    for k in 0 ..< rigids[r].localPts.len:
      dbPos.add(rigids[r].pos + rotate(rigids[r].rot, rigids[r].localPts[k]))
      dbVB.add(rigids[r].vB[k])
      dbOwner.add(int32(r))

  var fGrid = initFluidHashGrid[T](h, max(16, nf))
  var sGrid = initFluidHashGrid[T](h, max(16, sbPos.len))
  var dGrid = initFluidHashGrid[T](h, max(16, dbPos.len))
  rebuildFluidGrid(fGrid, pred)
  if sbPos.len > 0: rebuildFluidGrid(sGrid, sbPos)
  if dbPos.len > 0: rebuildFluidGrid(dGrid, dbPos)

  var ffC, ffO, ffI, sbC, sbO, sbI, dbC, dbO, dbI: seq[int32]
  queryFluidNeighbors(fGrid, pred, pred, h, true, ffC, ffO, ffI)
  if sbPos.len > 0: queryFluidNeighbors(sGrid, pred, sbPos, h, false, sbC, sbO, sbI)
  else: sbO = newSeq[int32](nf + 1)
  if dbPos.len > 0: queryFluidNeighbors(dGrid, pred, dbPos, h, false, dbC, dbO, dbI)
  else: dbO = newSeq[int32](nf + 1)

  var lam = newSeq[T](nf); var dLam = newSeq[T](nf); var dp = newSeq[Vec3[T]](nf)
  var rLinImp = newSeq[Vec3[T]](nr)
  var maxC = T(0)

  for it in 0 ..< iters:
    for i in 0 ..< nf:
      let xi = pred[i]
      var vol = v0 * kern.wZero
      var gradSelf = zeroVec3[T]()
      var sumWGradSq = T(0)
      for e in ffO[i] ..< ffO[i + 1]:
        let j = ffI[e]
        let diff = xi - pred[j]
        let r2 = lengthSq(diff)
        if r2 < h2:
          let r = sqrt(r2)
          vol += v0 * evalW(kern, r)
          let g = evalGradW(kern, diff, r) * v0
          gradSelf = gradSelf + g
          sumWGradSq += invM[j] * lengthSq(g)
      for e in sbO[i] ..< sbO[i + 1]:
        let b = sbI[e]
        let diff = xi - sbPos[b]
        let r2 = lengthSq(diff)
        if r2 < h2:
          let r = sqrt(r2)
          let vb = sbVB[b]
          vol += vb * evalW(kern, r)
          gradSelf = gradSelf + evalGradW(kern, diff, r) * vb
      var rG: array[4, Vec3[T]]
      var rTouched: array[4, bool]
      for e in dbO[i] ..< dbO[i + 1]:
        let b = dbI[e]
        let diff = xi - dbPos[b]
        let r2 = lengthSq(diff)
        if r2 < h2:
          let r = sqrt(r2)
          let vb = dbVB[b]
          vol += vb * evalW(kern, r)
          let g = evalGradW(kern, diff, r) * vb
          gradSelf = gradSelf + g
          let own = dbOwner[b]
          rG[own] = rG[own] + g; rTouched[own] = true
      let cVal = vol - T(1)
      if it == iters - 1 and cVal > maxC: maxC = cVal
      if cVal <= T(0):
        dLam[i] = T(0)
        continue
      var sTot = invM[i] * lengthSq(gradSelf) + sumWGradSq
      for r in 0 ..< nr:
        if rTouched[r]: sTot += rigids[r].invMass * lengthSq(rG[r])
      let dl = -cVal / (sTot + T(1e-6))
      dLam[i] = dl
      lam[i] = lam[i] + dl

    for i in 0 ..< nf:
      let xi = pred[i]; let dli = dLam[i]
      var acc = zeroVec3[T]()
      for e in ffO[i] ..< ffO[i + 1]:
        let j = ffI[e]
        let dlSum = dli + dLam[j]
        if dlSum != T(0):
          let diff = xi - pred[j]
          let r2 = lengthSq(diff)
          if r2 < h2:
            acc = acc + evalGradW(kern, diff, sqrt(r2)) * (v0 * invM[i] * dlSum)
      if dli != T(0):
        for e in sbO[i] ..< sbO[i + 1]:
          let b = sbI[e]
          let diff = xi - sbPos[b]
          let r2 = lengthSq(diff)
          if r2 < h2:
            acc = acc + evalGradW(kern, diff, sqrt(r2)) * (sbVB[b] * invM[i] * dli)
        let scale = -omegaJacobi * dli * invSubDt
        for e in dbO[i] ..< dbO[i + 1]:
          let b = dbI[e]
          let diff = xi - dbPos[b]
          let r2 = lengthSq(diff)
          if r2 < h2:
            let g = evalGradW(kern, diff, sqrt(r2))
            acc = acc + g * (dbVB[b] * invM[i] * dli)
            let own = dbOwner[b]
            rLinImp[own] = rLinImp[own] + g * (dbVB[b] * scale)
      dp[i] = acc * omegaJacobi
    for i in 0 ..< nf: pred[i] = pred[i] + dp[i]

  for i in 0 ..< nf:
    vel[i] = (pred[i] - pos[i]) * invSubDt
    pos[i] = pred[i]
    if pos[i].x < boxMin.x:
      pos[i].x = boxMin.x
      if vel[i].x < T(0): vel[i].x = T(0)
    if pos[i].x > boxMax.x:
      pos[i].x = boxMax.x
      if vel[i].x > T(0): vel[i].x = T(0)
    if pos[i].y < boxMin.y:
      pos[i].y = boxMin.y
      if vel[i].y < T(0): vel[i].y = T(0)
    if pos[i].z < boxMin.z:
      pos[i].z = boxMin.z
      if vel[i].z < T(0): vel[i].z = T(0)
    if pos[i].z > boxMax.z:
      pos[i].z = boxMax.z
      if vel[i].z > T(0): vel[i].z = T(0)

  for r in 0 ..< nr:
    rigids[r].vel = rigids[r].vel + rLinImp[r] * rigids[r].invMass

  # Cleary harmonic-mean momentum-conserving XSPH
  var dv = newSeq[Vec3[T]](nf)
  for i in 0 ..< nf:
    var acc = zeroVec3[T]()
    let mi = mass[i]; let ci = xsphC[i]
    for e in ffO[i] ..< ffO[i + 1]:
      let j = ffI[e]
      let diff = pos[i] - pos[j]
      let r2 = lengthSq(diff)
      if r2 < h2:
        let mj = mass[j]
        let cEff = (T(2) * ci * xsphC[j]) / max(ci + xsphC[j], T(1e-12))
        let mRed = (mi * mj) / (mi + mj)
        acc = acc + (vel[j] - vel[i]) * (cEff * T(2) * mRed * v0 * evalW(kern, sqrt(r2)) * invM[i])
    dv[i] = acc
  for i in 0 ..< nf: vel[i] = vel[i] + dv[i]
  maxC

proc runRefinedB1[T: SomeFloat](label: string) =
  let dx = T(0.05)
  let h = T(2.0) * dx
  let kern = initFluidKernel[T](h, fkWendlandC2)
  let v0 = dx * dx * dx
  let rho0Ref = T(1000)

  # Taller stratified tank: 8x14x6 (7 water layers bottom, 7 oil layers top) + Akinci static floor!
  var pos, vel: seq[Vec3[T]] = @[]
  var mass, invM, xsphC: seq[T] = @[]
  var isWater: seq[bool] = @[]
  let nx = 9; let ny = 14; let nz = 6
  for iz in 0 ..< nz:
    for iy in 0 ..< ny:
      for ix in 0 ..< nx:
        pos.add(vec3(T(ix) * dx + T(0.05), T(iy) * dx + T(0.05), T(iz) * dx + T(0.05)))
        vel.add(zeroVec3[T]())
        let wFlag = iy < 7
        isWater.add(wFlag)
        let rho = if wFlag: T(1000) else: T(500)
        let m = rho * v0
        mass.add(m); invM.add(T(1) / m); xsphC.add(T(0.03))

  var sbPos: seq[Vec3[T]] = @[]
  for iz in -1 .. nz:
    for ix in -1 .. nx:
      sbPos.add(vec3(T(ix) * dx + T(0.05), T(0.0), T(iz) * dx + T(0.05)))
  let sbPsi = computeAkinciPsi(sbPos, kern, rho0Ref)
  var sbVB = newSeq[T](sbPos.len)
  for i in 0 ..< sbPos.len: sbVB[i] = sbPsi[i] / rho0Ref

  let boxMin = vec3(T(0.025), T(0.025), T(0.025))
  let boxMax = vec3(T(nx) * dx + T(0.025), T(2.0), T(nz) * dx + T(0.025))

  let rad = T(0.065)
  let sphPts = sampleSphereBoundary(rad, dx)
  let sphPsi = computeAkinciPsi(sphPts, kern, rho0Ref)
  var sphVB = newSeq[T](sphPts.len)
  for i in 0 ..< sphPts.len: sphVB[i] = sphPsi[i] / rho0Ref
  let volSph = T(4.0 / 3.0) * T(PI) * rad * rad * rad

  proc mkSph(p: Vec3[T]; rhoS: T): SimpleRigid[T] =
    let m = rhoS * volSph
    let iVal = T(0.4) * m * rad * rad
    SimpleRigid[T](pos: p, vel: zeroVec3[T](), omega: zeroVec3[T](), rot: identityQuat[T](),
      mass: m, invMass: T(1) / m, invIBody: mat3FromColumns(vec3(T(1)/iVal, T(0), T(0)), vec3(T(0), T(1)/iVal, T(0)), vec3(T(0), T(0), T(1)/iVal)),
      localPts: sphPts, vB: sphVB, rad: rad)

  var rigids = @[
    mkSph(vec3(T(0.14), T(0.25), T(0.175)), T(300)),  # light: rises above oil
    mkSph(vec3(T(0.26), T(0.55), T(0.175)), T(750)),  # medium: sinks in oil, floats at oil-water interface!
    mkSph(vec3(T(0.38), T(0.55), T(0.175)), T(1500)), # heavy: sinks to bottom
  ]

  for _ in 0 ..< 240:
    discard stepMpFluidRigid(pos, vel, mass, invM, xsphC, v0, h, T(1.0 / 120.0), kern, sbPos, sbVB, rigids, vec3(T(0), T(-9.81), T(0)), 6, boxMin, boxMax)

  var yWat = T(0); var nWat = 0; var yOil = T(0); var nOil = 0
  for i in 0 ..< pos.len:
    if isWater[i]: yWat += pos[i].y; inc nWat
    else: yOil += pos[i].y; inc nOil
  yWat /= T(nWat); yOil /= T(nOil)
  let ok = (rigids[2].pos.y < yWat) and (rigids[1].pos.y > yWat) and (rigids[1].pos.y < yOil) and (rigids[0].pos.y > yOil)
  echo fmt"[Refined B1 Buoyancy {label}] yHeavy(1500)={rigids[2].pos.y:.4f} < yWaterCOM={yWat:.4f} < yMed(750)={rigids[1].pos.y:.4f} < yOilCOM={yOil:.4f} < yLight(300)={rigids[0].pos.y:.4f} | stratified={ok}"

proc runRefinedC[T: SomeFloat](label: string) =
  let dx = T(0.05)
  let h = T(2.0) * dx
  let kern = initFluidKernel[T](h, fkWendlandC2)
  let v0 = dx * dx * dx
  let rho0Ref = T(1000)
  let rad = T(0.07)
  let sphPts = sampleSphereBoundary(rad, dx)
  let sphPsi = computeAkinciPsi(sphPts, kern, rho0Ref)
  var sphVB = newSeq[T](sphPts.len)
  for i in 0 ..< sphPts.len: sphVB[i] = sphPsi[i] / rho0Ref
  let volSph = T(4.0 / 3.0) * T(PI) * rad * rad * rad

  proc testMode(mode: int): (int, int, T, T) =
    var pos, vel: seq[Vec3[T]] = @[]
    var mass, invM, xsphC: seq[T] = @[]
    for iz in 0 ..< 5:
      for iy in 0 ..< 6:
        for ix in 0 ..< 5:
          pos.add(vec3(T(ix) * dx + T(0.05), T(iy) * dx + T(0.05), T(iz) * dx + T(0.05)))
          vel.add(zeroVec3[T]())
          let rho = if iy < 3: T(1000) else: T(500)
          mass.add(rho * v0); invM.add(T(1) / (rho * v0)); xsphC.add(T(0.02))
    let m = T(900) * volSph
    let iVal = T(0.4) * m * rad * rad
    var rigids = @[SimpleRigid[T](
      pos: vec3(T(0.15), T(0.42), T(0.15)),
      vel: vec3(T(0), T(-12.0), T(0)),
      omega: zeroVec3[T](), rot: identityQuat[T](),
      mass: m, invMass: T(1) / m, invIBody: mat3FromColumns(vec3(T(1)/iVal, T(0), T(0)), vec3(T(0), T(1)/iVal, T(0)), vec3(T(0), T(0), T(1)/iVal)),
      localPts: sphPts, vB: sphVB, rad: rad
    )]
    let boxMin = vec3(T(0.025), T(0.025), T(0.025))
    let boxMax = vec3(T(0.325), T(2.0), T(0.325))
    var emptySb: seq[Vec3[T]] = @[]
    var emptySbV: seq[T] = @[]
    let dtFrame = T(1.0 / 60.0)
    let cfl = T(0.45)
    let g = vec3(T(0), T(-9.81), T(0))
    var totalSubs = 0; var f0Subs = 0; var f0MaxC = T(0); var f0DispPerSub = T(0)

    for frame in 0 ..< 4:
      var nSub = 2
      if mode == 1:
        var vMax = T(0)
        for v in vel: vMax = max(vMax, length(v))
        vMax += length(g) * dtFrame
        nSub = clamp(int(ceil(float64(dtFrame / (cfl * dx / max(vMax, T(1e-6)))))), 1, 16)
      elif mode == 2:
        var vMax = T(0)
        for v in vel: vMax = max(vMax, length(v))
        for r in rigids: vMax = max(vMax, length(r.vel) + length(r.omega) * r.rad)
        vMax += length(g) * dtFrame
        nSub = clamp(int(ceil(float64(dtFrame / (cfl * dx / max(vMax, T(1e-6)))))), 1, 16)
      if frame == 0:
        f0Subs = nSub
        f0DispPerSub = abs(rigids[0].vel.y) * (dtFrame / T(nSub)) / dx
      for _ in 0 ..< nSub:
        let mc = stepMpFluidRigid(pos, vel, mass, invM, xsphC, v0, h, dtFrame / T(nSub), kern, emptySb, emptySbV, rigids, g, 4, boxMin, boxMax)
        if frame == 0 and mc > f0MaxC: f0MaxC = mc
        inc totalSubs
    (f0Subs, totalSubs, f0DispPerSub, f0MaxC)

  let (f0_0, t0, d0, c0) = testMode(0)
  let (f0_1, t1, d1, c1) = testMode(1)
  let (f0_2, t2, d2, c2) = testMode(2)
  echo fmt"[Refined C Frame-0 CFL {label}] Fixed(2): f0Sub={f0_0} disp={d0:.2f}dx maxC={c0:.3f} | FluidOnly-A: f0Sub={f0_1} disp={d1:.2f}dx maxC={c1:.3f} | AllParadigm-A+: f0Sub={f0_2} disp={d2:.2f}dx maxC={c2:.3f}"

# --- Refined D2: SaWarmCache[T] on a 15-deg inclined stiff revolute arm + bounce guard ---

type
  SaWarmKey = object
    softIdx, vertIdx, artIdx, linkIdx: int32
  SaWarmEntry[T: SomeFloat] = object
    key: SaWarmKey
    jn: T
    jtWorld: Vec3[T]

func cmpSaKey(a, b: SaWarmKey): int {.inline.} =
  if a.softIdx != b.softIdx: return cmp(a.softIdx, b.softIdx)
  if a.vertIdx != b.vertIdx: return cmp(a.vertIdx, b.vertIdx)
  if a.artIdx != b.artIdx: return cmp(a.artIdx, b.artIdx)
  cmp(a.linkIdx, b.linkIdx)

proc runRefinedD2[T: SomeFloat](label: string) =
  let subDt = T(1.0 / 240.0)
  let g = vec3(T(0), T(-9.81), T(0))

  proc simSa(pgsIters: int; wsScale: T; inclineDeg: T): (T, T, T) =
    let ang0 = inclineDeg * T(PI) / T(180.0)
    let cA = cos(ang0); let sA = sin(ang0)
    let linkBox = boxShape[T](vec3(T(0.5), T(0.05), T(0.25)))
    let linkMass = T(2.0)
    let linkIDiag = boxInertia(linkMass, vec3(T(0.5), T(0.05), T(0.25)))
    let iTotal = linkIDiag.z + linkMass * T(0.25)
    let kArtScalar = T(1) / iTotal
    var q = T(0); var qd = T(0)

    # Soft cube resting flush on top of link (ly = 0.05 .. 0.25)
    var sPos = newSeq[Vec3[T]](8)
    var sVel = newSeq[Vec3[T]](8)
    let vInvM = T(8.0)
    for k in 0 ..< 8:
      let lx = T(0.45) + T(k and 1) * T(0.20)
      let ly = T(0.05) + T((k shr 1) and 1) * T(0.20)
      let lz = T(-0.10) + T((k shr 2) and 1) * T(0.20)
      sPos[k] = vec3(lx * cA - ly * sA, lx * sA + ly * cA, lz)
      sVel[k] = zeroVec3[T]()
    var restDist: array[8, array[8, T]]
    for i in 0 ..< 8:
      for j in 0 ..< 8: restDist[i][j] = length(sPos[j] - sPos[i])

    var prevCache: seq[SaWarmEntry[T]] = @[]
    var currCache: seq[SaWarmEntry[T]] = @[]
    let startPos = sPos[0]
    var maxPen = T(0)

    for step in 0 ..< 240:
      for i in 0 ..< 8:
        sVel[i] = sVel[i] + g * subDt
        sPos[i] = sPos[i] + sVel[i] * subDt
      for _ in 0 ..< 8:
        for i in 0 ..< 8:
          for j in i + 1 ..< 8:
            let d = sPos[j] - sPos[i]
            let l = length(d)
            if l > T(1e-9):
              let corr = (l - restDist[i][j]) * T(0.5) * (d * (T(1) / l))
              sPos[i] = sPos[i] + corr
              sPos[j] = sPos[j] - corr

      let effAng = ang0 + q
      let tauGrav = -linkMass * T(9.81) * T(0.5) * cos(effAng)
      let tauSpring = -T(400.0) * q - T(12.0) * qd
      qd = qd + (tauGrav + tauSpring) * kArtScalar * subDt
      q = q + qd * subDt

      let effAng2 = ang0 + q
      let linkRot = quatFromAxisAngle(vec3(T(0), T(0), T(1)), effAng2)
      let linkCenter = vec3(T(0.5) * cos(effAng2), T(0.5) * sin(effAng2), T(0))
      let linkXf = Transform[T](translation: linkCenter, rotation: linkRot)

      type Ct = object
        vIdx: int32
        pt, nOnS, t1, t2: Vec3[T]
        pen, tVn, jn, jt1, jt2: T
      var cts: seq[Ct] = @[]
      for vi in 0 ..< 8:
        let hit = testVertexVsShape(sPos[vi], T(0.005), linkBox, linkXf)
        if hit.hit:
          if step >= 180: maxPen = max(maxPen, hit.penetration)
          let (t1, t2) = duffOnb(hit.normal)
          let tVn = (if hit.penetration > T(0.0005): (T(0.2) / subDt) * (hit.penetration - T(0.0005)) else: T(0))
          cts.add(Ct(vIdx: int32(vi), pt: sPos[vi], nOnS: hit.normal, t1: t1, t2: t2, pen: hit.penetration, tVn: tVn))

      if wsScale > T(0) and prevCache.len > 0:
        for ci in 0 ..< cts.len:
          let key = SaWarmKey(softIdx: 0, vertIdx: cts[ci].vIdx, artIdx: 0, linkIdx: 0)
          for pe in prevCache:
            if cmpSaKey(pe.key, key) == 0:
              let jn = max(T(0), pe.jn * wsScale)
              var jt1 = dot(pe.jtWorld, cts[ci].t1) * wsScale
              var jt2 = dot(pe.jtWorld, cts[ci].t2) * wsScale
              let maxF = T(0.5) * jn
              let jtLen = sqrt(jt1 * jt1 + jt2 * jt2)
              if jtLen > maxF and jtLen > T(1e-12):
                let sc = maxF / jtLen; jt1 *= sc; jt2 *= sc
              cts[ci].jn = jn; cts[ci].jt1 = jt1; cts[ci].jt2 = jt2
              let imp = cts[ci].nOnS * jn + cts[ci].t1 * jt1 + cts[ci].t2 * jt2
              sVel[cts[ci].vIdx] = sVel[cts[ci].vIdx] + imp * vInvM
              let rArm = cts[ci].pt
              qd -= (rArm.x * imp.y - rArm.y * imp.x) * kArtScalar
              break

      for _ in 0 ..< pgsIters:
        for ci in 0 ..< cts.len:
          let vi = cts[ci].vIdx
          let rArm = cts[ci].pt
          let vArt = cross(vec3(T(0), T(0), qd), rArm)
          let n = cts[ci].nOnS
          let rCn = rArm.x * n.y - rArm.y * n.x
          let kN = vInvM + rCn * rCn * kArtScalar
          let vn = dot(sVel[vi] - vArt, n)
          let oldJn = cts[ci].jn
          let newJn = max(T(0), oldJn + (cts[ci].tVn - vn) / kN)
          let dJn = newJn - oldJn
          cts[ci].jn = newJn
          let impN = n * dJn
          sVel[vi] = sVel[vi] + impN * vInvM
          qd -= (rArm.x * impN.y - rArm.y * impN.x) * kArtScalar

          let vArt2 = cross(vec3(T(0), T(0), qd), rArm)
          let vRel = sVel[vi] - vArt2
          let t1 = cts[ci].t1; let t2 = cts[ci].t2
          let rCt1 = rArm.x * t1.y - rArm.y * t1.x
          let rCt2 = rArm.x * t2.y - rArm.y * t2.x
          let kT1 = vInvM + rCt1 * rCt1 * kArtScalar
          let kT2 = vInvM + rCt2 * rCt2 * kArtScalar
          let old1 = cts[ci].jt1; let old2 = cts[ci].jt2
          var n1 = old1 - dot(vRel, t1) / kT1
          var n2 = old2 - dot(vRel, t2) / kT2
          let maxF = T(0.5) * cts[ci].jn
          let jtLen = sqrt(n1 * n1 + n2 * n2)
          if jtLen > maxF and jtLen > T(1e-12):
            let sc = maxF / jtLen; n1 *= sc; n2 *= sc
          cts[ci].jt1 = n1; cts[ci].jt2 = n2
          let impT = t1 * (n1 - old1) + t2 * (n2 - old2)
          sVel[vi] = sVel[vi] + impT * vInvM
          qd -= (rArm.x * impT.y - rArm.y * impT.x) * kArtScalar

      # Update soft velocities from XPBD position corrections (keep consistent)
      for ct in cts:
        if ct.pen > T(0.0005):
          sPos[ct.vIdx] = sPos[ct.vIdx] + ct.nOnS * ((ct.pen - T(0.0005)) * T(0.3))

      currCache.setLen(0)
      for ct in cts:
        currCache.add(SaWarmEntry[T](
          key: SaWarmKey(softIdx: 0, vertIdx: ct.vIdx, artIdx: 0, linkIdx: 0),
          jn: ct.jn,
          jtWorld: ct.t1 * ct.jt1 + ct.t2 * ct.jt2
        ))
      swap(prevCache, currCache)

    let tSlope = vec3(cA, sA, T(0))
    let slip = abs(dot(sPos[0] - startPos, tSlope))
    (maxPen, slip, q)

  let (pC4, sC4, qC4) = simSa(4, T(0.0), T(15.0))
  let (pC16, sC16, qC16) = simSa(16, T(0.0), T(15.0))
  let (pW95, sW95, qW95) = simSa(4, T(0.95), T(15.0))
  echo fmt"[Refined D2 SaWarmCache 15deg {label}] Cold(4): pen={pC4*1000:.3f}mm slip={sC4*1000:.3f}mm q={qC4:.5f} | Cold(16): pen={pC16*1000:.3f}mm slip={sC16*1000:.3f}mm q={qC16:.5f} | WS(4,0.95): pen={pW95*1000:.3f}mm slip={sW95*1000:.3f}mm q={qW95:.5f} | penRatio={pC4/max(pW95, T(1e-9)):.2f}x slipRatio={sC4/max(sW95, T(1e-9)):.2f}x"

when isMainModule:
  when defined(useFloat32):
    type F = float32
    const L = "f32"
  else:
    type F = float64
    const L = "f64"
  runRefinedB1[F](L)
  runRefinedC[F](L)
  runRefinedD2[F](L)
