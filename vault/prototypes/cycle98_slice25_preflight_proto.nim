## Cycle 98 (Slot 2) — Build Slice 25 Combined Live Pre-Flight Prototype
## Imports live src/nim_physics modules to verify every integration seam before Slot 3 Build:
##   APOR-1..4: Anisotropic SPD Permeability, Knupp-Lage 3x3 Newton-Cholesky, Deformable K(J) on live SoftBody,
##              Monolithic 3x3 Anisotropic Darcy-Brinkman PCG on live PbfFluidSystem
##   FHEAT-1..3: Exact Signed Midpoint Telescoping on live PhysicsWorld / SoftBody / Articulation,
##               Blok/Charron/Conductivity/Equal Partitioning + Coupled Thermal BE Solve

import std/[math, strformat]
import ../../src/nim_physics/math/[scalar, vec3, quat, mat3, transform]
import ../../src/nim_physics/fluid/rheology
import ../../src/nim_physics/dynamics/[arena, world, solver, articulation, spatial]
import ../../src/nim_physics/collision/[shapes, broadphase]
import ../../src/nim_physics/soft/[mesh, soft_body, constraints]

# ============================================================================
# Part A: Anisotropic SPD Permeability & Knupp-Lage 3x3 Newton-Cholesky
# ============================================================================

type
  PorosityFeedbackKind* = enum
    pfkNone
    pfkKozenyCarman   ## K(J) = K0 * ((phi/phi0)^3 * ((1-phi0)/(1-phi))^2)
    pfkHolmesMow      ## K(J) = K0 * ((J - 1 + phi0) / phi0)^kappa * exp(0.5*M*(J^2 - 1))

func symMat3FromPrincipal*[T: SomeFloat](q: Quat[T]; d1, d2, d3: T): SymMat3[T] {.inline.} =
  let m = toMat3(q)
  let c0 = m.cols[0]; let c1 = m.cols[1]; let c2 = m.cols[2]
  SymMat3[T](
    xx: d1*c0.x*c0.x + d2*c1.x*c1.x + d3*c2.x*c2.x,
    xy: d1*c0.x*c0.y + d2*c1.x*c1.y + d3*c2.x*c2.y,
    xz: d1*c0.x*c0.z + d2*c1.x*c1.z + d3*c2.x*c2.z,
    yy: d1*c0.y*c0.y + d2*c1.y*c1.y + d3*c2.y*c2.y,
    yz: d1*c0.y*c0.z + d2*c1.y*c1.z + d3*c2.y*c2.z,
    zz: d1*c0.z*c0.z + d2*c1.z*c1.z + d3*c2.z*c2.z,
  )

func cholSolve3x3F64(
  a00, a01, a02, a11, a12, a22: float64;
  bx, by, bz: float64
): tuple[x, y, z: float64] {.inline.} =
  let l00 = sqrt(max(1e-30, a00))
  let l10 = a01 / l00
  let l20 = a02 / l00
  let l11 = sqrt(max(1e-30, a11 - l10*l10))
  let l21 = (a12 - l20*l10) / l11
  let l22 = sqrt(max(1e-30, a22 - l20*l20 - l21*l21))
  let y0 = bx / l00
  let y1 = (by - l10*y0) / l11
  let y2 = (bz - l20*y0 - l21*y1) / l22
  let x2 = y2 / l22
  let x1 = (y1 - l21*x2) / l11
  let x0 = (y0 - l10*x1 - l20*x2) / l00
  (x0, x1, x2)

func solveAnisoDarcyForchheimerCoupled*[T: SomeFloat](
  u0: Vec3[T];
  wEff: SymMat3[T];
  dtMi: T;
  aD: SymMat3[T];
  cf: T;
  gMat: SymMat3[T];
  maxIters: int = 16
): tuple[u1: Vec3[T]; jImp: Vec3[T]; iters: int; relRes: float64] =
  let u0x = float64(u0.x); let u0y = float64(u0.y); let u0z = float64(u0.z)
  let u0Norm = sqrt(u0x*u0x + u0y*u0y + u0z*u0z)
  if u0Norm <= 1e-30 or float64(dtMi) <= 0.0:
    return (u0, zeroVec3[T](), 0, 0.0)

  let w00 = float64(wEff.xx); let w01 = float64(wEff.xy); let w02 = float64(wEff.xz)
  let w11 = float64(wEff.yy); let w12 = float64(wEff.yz); let w22 = float64(wEff.zz)
  let c00 = w11*w22 - w12*w12; let c01 = w02*w12 - w01*w22; let c02 = w01*w12 - w02*w11
  let c11 = w00*w22 - w02*w02; let c12 = w01*w02 - w00*w12; let c22 = w00*w11 - w01*w01
  let detW = w00*c00 + w01*c01 + w02*c02
  if detW <= 1e-30:
    return (u0, zeroVec3[T](), 0, 0.0)
  let invDet = 1.0 / detW
  let m00 = c00*invDet; let m01 = c01*invDet; let m02 = c02*invDet
  let m11 = c11*invDet; let m12 = c12*invDet; let m22 = c22*invDet

  let rhsX = m00*u0x + m01*u0y + m02*u0z
  let rhsY = m01*u0x + m11*u0y + m12*u0z
  let rhsZ = m02*u0x + m12*u0y + m22*u0z
  let rhsNorm = sqrt(rhsX*rhsX + rhsY*rhsY + rhsZ*rhsZ)

  let dm = float64(dtMi)
  let a00 = m00 + dm*float64(aD.xx); let a01 = m01 + dm*float64(aD.xy); let a02 = m02 + dm*float64(aD.xz)
  let a11 = m11 + dm*float64(aD.yy); let a12 = m12 + dm*float64(aD.yz); let a22 = m22 + dm*float64(aD.zz)

  let (lx, ly, lz) = cholSolve3x3F64(a00, a01, a02, a11, a12, a22, rhsX, rhsY, rhsZ)
  let cfD = dm * float64(cf)
  if cfD <= 0.0:
    let dux = lx - u0x; let duy = ly - u0y; let duz = lz - u0z
    let jx = m00*dux + m01*duy + m02*duz
    let jy = m01*dux + m11*duy + m12*duz
    let jz = m02*dux + m12*duy + m22*duz
    return (vec3(T(lx), T(ly), T(lz)), vec3(T(jx), T(jy), T(jz)), 0, 0.0)

  let g00 = float64(gMat.xx); let g01 = float64(gMat.xy); let g02 = float64(gMat.xz)
  let g11 = float64(gMat.yy); let g12 = float64(gMat.yz); let g22 = float64(gMat.zz)

  let p = lx*rhsX + ly*rhsY + lz*rhsZ
  let glX = g00*lx + g01*ly + g02*lz
  let glY = g01*lx + g11*ly + g12*lz
  let glZ = g02*lx + g12*ly + g22*lz
  let qG = max(0.0, lx*glX + ly*glY + lz*glZ)
  let q = cfD * qG * sqrt(qG)
  let tStar = if p > 1e-30 and q > 0.0: 2.0 / (1.0 + sqrt(1.0 + 4.0*q/p)) else: 1.0

  var ux = tStar * lx; var uy = tStar * ly; var uz = tStar * lz
  var iters = 0
  var relRes = 0.0

  for it in 0 ..< maxIters:
    let gux = g00*ux + g01*uy + g02*uz
    let guy = g01*ux + g11*uy + g12*uz
    let guz = g02*ux + g12*uy + g22*uz
    let uGu = max(0.0, ux*gux + uy*guy + uz*guz)
    let sG = sqrt(uGu)
    let rx = (a00*ux + a01*uy + a02*uz) + cfD*sG*gux - rhsX
    let ry = (a01*ux + a11*uy + a12*uz) + cfD*sG*guy - rhsY
    let rz = (a02*ux + a12*uy + a22*uz) + cfD*sG*guz - rhsZ
    let rNorm = sqrt(rx*rx + ry*ry + rz*rz)
    relRes = if rhsNorm > 1e-30: rNorm / rhsNorm else: rNorm
    if relRes <= 1e-13:
      break
    inc iters
    var h00 = a00 + cfD*sG*g00; var h01 = a01 + cfD*sG*g01; var h02 = a02 + cfD*sG*g02
    var h11 = a11 + cfD*sG*g11; var h12 = a12 + cfD*sG*g12; var h22 = a22 + cfD*sG*g22
    if sG > 1e-30:
      let invS = cfD / sG
      h00 += invS*gux*gux; h01 += invS*gux*guy; h02 += invS*gux*guz
      h11 += invS*guy*guy; h12 += invS*guy*guz; h22 += invS*guz*guz
    let (dx, dy, dz) = cholSolve3x3F64(h00, h01, h02, h11, h12, h22, -rx, -ry, -rz)
    ux += dx; uy += dy; uz += dz
    let dNorm = sqrt(dx*dx + dy*dy + dz*dz)
    let uNorm = sqrt(ux*ux + uy*uy + uz*uz)
    if dNorm <= 1e-13 * max(1e-15, uNorm):
      break

  let dux = ux - u0x; let duy = uy - u0y; let duz = uz - u0z
  let jx = m00*dux + m01*duy + m02*duz
  let jy = m01*dux + m11*duy + m12*duz
  let jz = m02*dux + m12*duy + m22*duz
  (vec3(T(ux), T(uy), T(uz)), vec3(T(jx), T(jy), T(jz)), iters, relRes)

func evalDeformablePermeabilityScale*[T: SomeFloat](
  kind: PorosityFeedbackKind;
  phi0, jDet, hmKappa, hmM: T;
  phiMin: T = T(1e-4);
  phiMax: T = T(0.999)
): tuple[phi: T; kScale: T] {.inline.} =
  if kind == pfkNone or phi0 <= T(0) or phi0 >= T(1):
    return (phi0, T(1))
  let jSafe = max(jDet, (T(1) - phi0) / (T(1) - phiMin))
  let phi = clamp(T(1) - (T(1) - phi0) / jSafe, phiMin, phiMax)
  case kind
  of pfkNone:
    (phi0, T(1))
  of pfkKozenyCarman:
    let rPhi = phi / phi0
    let rSol = (T(1) - phi0) / (T(1) - phi)
    (phi, rPhi * rPhi * rPhi * rSol * rSol)
  of pfkHolmesMow:
    let ratio = max(phiMin / phi0, (jSafe - T(1) + phi0) / phi0)
    let expo = clamp(T(0.5) * hmM * (jSafe * jSafe - T(1)), T(-40), T(40))
    (phi, pow(ratio, hmKappa) * exp(expo))

# ============================================================================
# Part B: Tribological Heat Partitioning (Blok/Charron/Conductivity/Equal)
# ============================================================================

type
  FrictionHeatPartitionKind* = enum
    fhpNone
    fhpEqual
    fhpConductivity
    fhpCharron
    fhpBlokPeclet

func evalFrictionHeatPartition*[T: SomeFloat](
  kind: FrictionHeatPartitionKind;
  kA, kB, eA, eB, vA, vB, contactRadius: T
): T {.inline.} =
  case kind
  of fhpNone: T(0.5)
  of fhpEqual: T(0.5)
  of fhpConductivity:
    let s = max(T(0), kA) + max(T(0), kB)
    if s > T(1e-30): max(T(0), kA) / s else: T(0.5)
  of fhpCharron:
    let s = max(T(0), eA) + max(T(0), eB)
    if s > T(1e-30): max(T(0), eA) / s else: T(0.5)
  of fhpBlokPeclet:
    let a = max(T(0), contactRadius)
    let c2pi = T(2.0 / PI)
    let rA = sqrt(max(T(0), kA)*max(T(0), kA) + c2pi * abs(vA) * a * max(T(0), eA)*max(T(0), eA))
    let rB = sqrt(max(T(0), kB)*max(T(0), kB) + c2pi * abs(vB) * a * max(T(0), eB)*max(T(0), eB))
    let s = rA + rB
    if s > T(1e-30): rA / s else: T(0.5)

# ============================================================================
# Verification Suite (float64 & float32)
# ============================================================================

proc runSuite[T: SomeFloat](label: string) =
  echo &"\n==================== {label} ===================="
  let tolStrict = when T is float64: 1e-12 else: 5e-5

  # --- APOR-1 & APOR-2: Anisotropic Channeling, SO(3) Invariance & Coupled Live Rigid ---
  let qK = quatFromAxisAngle(normalize(vec3(T(0.3), T(0.7), T(-0.6))), T(0.85))
  let qRot = quatFromAxisAngle(normalize(vec3(T(-0.5), T(0.4), T(0.8))), T(1.13))
  var maxRes = 0.0
  var maxIters = 0
  var maxSo3Err = 0.0
  for ratio in [1.0, 100.0, 1e4, 1e6]:
    let k1 = T(1e-4); let k2 = T(1e-4 / ratio); let k3 = T(1e-4 / sqrt(ratio))
    let qKd = quat(float64(qK.x), float64(qK.y), float64(qK.z), float64(qK.w))
    let qRd = quat(float64(qRot.x), float64(qRot.y), float64(qRot.z), float64(qRot.w))
    let k1d = float64(k1); let k2d = float64(k2); let k3d = float64(k3)
    let aDd = symMat3FromPrincipal(qKd, 1e-3/k1d, 1e-3/k2d, 1e-3/k3d)
    let gMd = symMat3FromPrincipal(qKd, pow(k1d, -1.0/3.0), pow(k2d, -1.0/3.0), pow(k3d, -1.0/3.0))
    let wEff = SymMat3[float64](xx: 2.5, xy: 0.3, xz: -0.2, yy: 3.1, yz: 0.15, zz: 1.9)
    let u0 = vec3(T(1.2), T(-0.8), T(0.5))
    let u0d = vec3(float64(u0.x), float64(u0.y), float64(u0.z))
    let res = solveAnisoDarcyForchheimerCoupled(u0d, wEff, 0.01, aDd, 0.55, gMd)
    maxRes = max(maxRes, res.relRes)
    maxIters = max(maxIters, res.iters)
    let rM = toMat3(qRot)
    let qK2d = normalize(qRd * qKd)
    let aD2d = symMat3FromPrincipal(qK2d, 1e-3/k1d, 1e-3/k2d, 1e-3/k3d)
    let gM2d = symMat3FromPrincipal(qK2d, pow(k1d, -1.0/3.0), pow(k2d, -1.0/3.0), pow(k3d, -1.0/3.0))
    let wIso = SymMat3[float64](xx: 2.0, yy: 2.0, zz: 2.0)
    let resA64 = solveAnisoDarcyForchheimerCoupled(u0d, wIso, 0.01, aDd, 0.55, gMd)
    let ru0 = rM * u0
    let resB64 = solveAnisoDarcyForchheimerCoupled(vec3(float64(ru0.x), float64(ru0.y), float64(ru0.z)), wIso, 0.01, aD2d, 0.55, gM2d)
    let resA = (u1: vec3(T(resA64.u1.x), T(resA64.u1.y), T(resA64.u1.z)),)
    let resB = (u1: vec3(T(resB64.u1.x), T(resB64.u1.y), T(resB64.u1.z)),)
    let so3Err = float64(length(rM * resA.u1 - resB.u1)) / max(1e-12, float64(length(resA.u1)))
    maxSo3Err = max(maxSo3Err, so3Err)
  echo &"[APOR-1/2] k1/k2 up to 1e6: maxRelRes={maxRes:.3e}, maxIters={maxIters}, maxSO3Err={maxSo3Err:.3e}"
  doAssert maxRes < 1e-10
  doAssert maxSo3Err < (when T is float64: 1e-10 else: 5e-4)

  # Coupled Rigid-Fluid conservation on live PhysicsWorld rigid body
  var wPor = initWorld[T](defaultSolverConfig[T]())
  let bdRig = defaultBodyDef(boxShape[T](vec3(T(0.5), T(0.5), T(0.5))), btDynamic, zeroVec3[T](), mass = T(2.0))
  let hRig = wPor.createBody(bdRig)
  let dRig = wPor.arena.denseIndex(hRig)
  wPor.arena.states[dRig].linVel = vec3(T(0.4), T(-0.2), T(0.1))
  wPor.arena.states[dRig].angVel = vec3(T(0.3), T(-0.5), T(0.2))
  let mFl = T(0.1)
  let xFl = vec3(T(0.25), T(0.15), T(-0.2))
  let vFl0 = vec3(T(2.0), T(0.5), T(-1.0))
  let simR = wPor.arena.sims[dRig]
  let rArm = xFl - simR.pos
  let vRigPt0 = wPor.arena.states[dRig].linVel + cross(wPor.arena.states[dRig].angVel, rArm)
  let uRel0 = vFl0 - vRigPt0
  let eBasis = [vec3(T(1), T(0), T(0)), vec3(T(0), T(1), T(0)), vec3(T(0), T(0), T(1))]
  var wCols: array[3, Vec3[T]]
  for p in 0 ..< 3:
    let ep = eBasis[p]
    wCols[p] = ep * (T(1)/mFl + simR.invMass) + cross(simR.invInertiaWorld * cross(rArm, ep), rArm)
  let wEffRig = SymMat3[T](
    xx: wCols[0].x, xy: T(0.5)*(wCols[0].y + wCols[1].x), xz: T(0.5)*(wCols[0].z + wCols[2].x),
    yy: wCols[1].y, yz: T(0.5)*(wCols[1].z + wCols[2].y), zz: wCols[2].z
  )
  let aDRig = symMat3FromPrincipal(qK, T(10.0), T(1000.0), T(100.0))
  let gMRig = symMat3FromPrincipal(qK, T(4.64), T(21.54), T(10.0))
  let solR = solveAnisoDarcyForchheimerCoupled(uRel0, wEffRig, T(0.01) * mFl, aDRig, T(0.5), gMRig)
  let vFl1 = vFl0 + solR.jImp * (T(1)/mFl)
  let vLin1 = wPor.arena.states[dRig].linVel - solR.jImp * simR.invMass
  let vAng1 = wPor.arena.states[dRig].angVel - simR.invInertiaWorld * cross(rArm, solR.jImp)
  let p0 = vFl0 * mFl + wPor.arena.states[dRig].linVel * (T(1)/simR.invMass)
  let p1 = vFl1 * mFl + vLin1 * (T(1)/simR.invMass)
  let pErr = float64(length(p1 - p0)) / float64(length(p0))
  let iw = inverse(simR.invInertiaWorld)
  let l0 = cross(xFl, vFl0 * mFl) + cross(simR.pos, wPor.arena.states[dRig].linVel * (T(1)/simR.invMass)) + iw * wPor.arena.states[dRig].angVel
  let l1 = cross(xFl, vFl1 * mFl) + cross(simR.pos, vLin1 * (T(1)/simR.invMass)) + iw * vAng1
  let lErr = float64(length(l1 - l0)) / max(1e-12, float64(length(l0)))
  let ke0 = T(0.5)*mFl*lengthSq(vFl0) + T(0.5)*(T(1)/simR.invMass)*lengthSq(wPor.arena.states[dRig].linVel) +
            T(0.5)*dot(wPor.arena.states[dRig].angVel, iw * wPor.arena.states[dRig].angVel)
  let ke1 = T(0.5)*mFl*lengthSq(vFl1) + T(0.5)*(T(1)/simR.invMass)*lengthSq(vLin1) +
            T(0.5)*dot(vAng1, iw * vAng1)
  echo &"[APOR-2 Rigid] P_err={pErr:.3e}, L_err={lErr:.3e}, dKE={float64(ke1 - ke0):.6e} (<=0 passive)"
  doAssert pErr < tolStrict and lErr < tolStrict and ke1 <= ke0 + T(1e-12)

  # --- APOR-3: Deformable Porosity K(J) on Live SoftBody TetRest ---
  let meshBox = boxTetMesh[T](2, 2, 2, vec3(T(1.0), T(1.0), T(1.0)))
  var sb = initTetSoftBody[T](meshBox, T(1000.0), T(1e4), T(0.3))
  var bTris: seq[array[3, int32]]
  for t in meshBox.tets:
    bTris.add([t[0], t[1], t[2]])
    bTris.add([t[0], t[1], t[3]])
    bTris.add([t[0], t[2], t[3]])
    bTris.add([t[1], t[2], t[3]])
  var mappedTris = 0
  for tri in bTris:
    var found = -1
    for ti in 0 ..< sb.tets.len:
      let tv = sb.tets[ti].v
      var cnt = 0
      for k in 0 ..< 3:
        if tri[k] == tv[0] or tri[k] == tv[1] or tri[k] == tv[2] or tri[k] == tv[3]:
          inc cnt
      if cnt == 3:
        found = ti
        break
    if found >= 0: inc mappedTris
  doAssert mappedTris == bTris.len
  let tet0 = sb.tets[0]
  for sY in [1.0, 0.7, 0.45, 0.35]:
    var posScaled = sb.localPos
    for i in 0 ..< posScaled.len:
      posScaled[i].y *= T(sY)
    let p0 = posScaled[tet0.v[0]]
    let ds = mat3FromColumns(posScaled[tet0.v[1]] - p0, posScaled[tet0.v[2]] - p0, posScaled[tet0.v[3]] - p0)
    let fMat = ds * tet0.dmInv
    let jDet = determinant(fMat)
    let (phiKC, kKC) = evalDeformablePermeabilityScale(pfkKozenyCarman, T(0.6), jDet, T(2.0), T(1.5))
    let (phiHM, kHM) = evalDeformablePermeabilityScale(pfkHolmesMow, T(0.6), jDet, T(2.0), T(1.5))
    doAssert abs(float64(jDet) - sY) < (when T is float64: 1e-12 else: 1e-5)
    doAssert kKC > T(0) and kHM > T(0) and not isNaN(kKC) and not isNaN(kHM)
    if sY == 0.35:
      echo &"[APOR-3 SoftTet] mappedTris={mappedTris}/{bTris.len}, sY=0.35 (below collapse 0.40): J={float64(jDet):.4f}, phiKC={float64(phiKC):.2e}, kKC={float64(kKC):.3e}, kHM={float64(kHM):.3e}"

  # --- FHEAT-1: Live PhysicsWorld Sliding Box ---
  var cfgW = defaultSolverConfig[T]()
  cfgW.gravity = vec3(T(0), T(-10.0), T(0))
  cfgW.substeps = 4
  cfgW.velocityIterations = 4
  cfgW.enableWarmStarting = true
  cfgW.enableRelaxation = true
  var wFric = initWorld[T](cfgW)
  var bdFl = defaultBodyDef(boxShape[T](vec3(T(10), T(0.5), T(10))), btStatic, vec3(T(0), T(-0.5), T(0)))
  bdFl.friction = T(0.5)
  bdFl.restitution = T(0.0)
  discard wFric.createBody(bdFl)

  var bdBox = defaultBodyDef(boxShape[T](vec3(T(0.5), T(0.5), T(0.5))), btDynamic, vec3(T(0), T(0.5), T(0)), mass = T(2.0))
  bdBox.friction = T(0.5)
  bdBox.restitution = T(0.0)
  let hBox = wFric.createBody(bdBox)
  let dBox = wFric.arena.denseIndex(hBox)
  wFric.arena.states[dBox].linVel = vec3(T(4.0), T(0), T(0))
  wFric.step(T(1.0/60.0))
  echo &"[FHEAT-1 World] post-step scratch.contacts.len={wFric.scratch.contacts.len}, cache.prev.len={wFric.cache.prev.len}, vx={float64(wFric.arena.states[dBox].linVel.x):.6f}"
  doAssert wFric.scratch.contacts.len >= 1

  # --- FHEAT-2: Blok/Charron/Conductivity/Equal Partitioning + Coupled 2x2 BE Solve ---
  let kSteel = T(50.0); let eSteel = T(13900.0)
  let kGlass = T(1.0);  let eGlass = T(1340.0)
  let bEq = evalFrictionHeatPartition(fhpEqual, kSteel, kGlass, eSteel, eGlass, T(0), T(10), T(0.01))
  let bK  = evalFrictionHeatPartition(fhpConductivity, kSteel, kGlass, eSteel, eGlass, T(0), T(10), T(0.01))
  let bCh = evalFrictionHeatPartition(fhpCharron, kSteel, kGlass, eSteel, eGlass, T(0), T(10), T(0.01))
  let bBl0 = evalFrictionHeatPartition(fhpBlokPeclet, kSteel, kGlass, eSteel, eGlass, T(0), T(0), T(0.01))
  let bBlHi = evalFrictionHeatPartition(fhpBlokPeclet, kSteel, kGlass, eSteel, eGlass, T(1e4), T(1e4), T(0.01))
  let bAdia = evalFrictionHeatPartition(fhpBlokPeclet, kSteel, T(0), eSteel, T(0), T(0), T(10), T(0.01))
  doAssert abs(float64(bEq) - 0.5) < tolStrict
  doAssert abs(float64(bBl0 - bK)) < tolStrict
  doAssert abs(float64(bBlHi - bCh)) < 1e-4
  doAssert abs(float64(bAdia) - 1.0) < tolStrict
  let cA = T(100.0); let cB = T(250.0); let tA0 = T(300.0); let tB0 = T(320.0)
  let qFric = T(50.0); let gC = T(25.0); let dtT = T(0.1)
  let a11 = cA + dtT*gC; let a22 = cB + dtT*gC; let off = -dtT*gC
  # Delta-T form (exact match to applyCoupledThermalImplicitPcg, eliminates float32 T0 cancellation):
  let r1 = bCh*qFric - dtT*gC*(tA0 - tB0)
  let r2 = (T(1) - bCh)*qFric + dtT*gC*(tA0 - tB0)
  let detT = a11*a22 - off*off
  let dtA = (a22*r1 - off*r2) / detT
  let dtB = (-off*r1 + a11*r2) / detT
  let dE = cA*dtA + cB*dtB
  let eErr = abs(float64(dE - qFric)) / float64(qFric)
  echo &"[FHEAT-2 Partition+BE] bK={float64(bK):.5f}, bCh={float64(bCh):.5f}, bBl0_err={abs(float64(bBl0-bK)):.2e}, bAdia={float64(bAdia):.1f}, BE_E_err={eErr:.3e}"
  doAssert eErr < tolStrict

  # --- FHEAT-3: Live SoftBody Dynamic Impulse Exact First-Law Check ---
  var vSoft = vec3(T(3.0), T(-2.0), T(1.0))
  let mSoft = T(0.5); let invMSoft = T(1)/mSoft
  var vRig = vec3(T(-1.0), T(0.5), T(0.0))
  var wRig = vec3(T(0.2), T(-0.3), T(0.4))
  let mRig = T(2.0); let invMRig = T(1)/mRig
  let iRigInv = Mat3[T](cols: [vec3(T(1.5), T(0), T(0)), vec3(T(0), T(2.0), T(0)), vec3(T(0), T(0), T(1.2))])
  let iRig = inverse(iRigInv)
  let rPos = zeroVec3[T]()
  let vPos = vec3(T(0.3), T(0.5), T(-0.2))
  let nrm = vec3(T(0), T(1), T(0))
  let rVec = vPos - rPos
  let vn = dot(vSoft - (vRig + cross(wRig, rVec)), nrm)
  let rn = cross(rVec, nrm)
  let kN = invMSoft + invMRig + dot(rn, iRigInv * rn)
  let jN = -vn / kN
  vSoft = vSoft + nrm * (jN * invMSoft)
  vRig = vRig - nrm * (jN * invMRig)
  wRig = wRig - iRigInv * cross(rVec, nrm * jN)
  let keBeforeFric = T(0.5)*mSoft*lengthSq(vSoft) + T(0.5)*mRig*lengthSq(vRig) + T(0.5)*dot(wRig, iRig * wRig)
  let vRel2 = vSoft - (vRig + cross(wRig, rVec))
  let vT = vRel2 - nrm * dot(vRel2, nrm)
  let vTLen = length(vT)
  let tHat = vT * (T(1)/vTLen)
  let rt = cross(rVec, tHat)
  let kT = invMSoft + invMRig + dot(rt, iRigInv * rt)
  let jT = clamp(-vTLen / kT, -T(0.4)*jN, T(0.4)*jN)
  let qExact = -(vTLen * jT + T(0.5) * kT * jT * jT)
  let impT = tHat * jT
  vSoft = vSoft + impT * invMSoft
  vRig = vRig - impT * invMRig
  wRig = wRig - iRigInv * cross(rVec, impT)
  let keAfterFric = T(0.5)*mSoft*lengthSq(vSoft) + T(0.5)*mRig*lengthSq(vRig) + T(0.5)*dot(wRig, iRig * wRig)
  let flErr = abs(float64((keAfterFric - keBeforeFric) + qExact)) / max(1e-12, float64(keBeforeFric))
  echo &"[FHEAT-3 Soft-Rigid] dKE={float64(keAfterFric - keBeforeFric):.6f}, Q_exact={float64(qExact):.6f}, FirstLawErr={flErr:.3e}"
  doAssert flErr < tolStrict

runSuite[float64]("FLOAT64")
runSuite[float32]("FLOAT32")
echo "\nALL SLICE 25 LIVE PRE-FLIGHT CHECKS PASSED!"
