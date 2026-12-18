## Cycle 18 Pre-Flight Prototype:
## 1. Singularity-free signed-atan2 dihedral bending (f64 & f32) + FD + symmetry + angular momentum
## 2. Isometric bending f32 gradient vs f64 exact gradient (diagnosing Cycle 16 FD artifact)
## 3. Conservative vs Dissipative 3D Force Fields (Yoshida4 / Verlet energy conservation, terminal velocity, buoyancy)
## 4. Soft-body settling + Coulomb ramp friction calibration (f64 & f32)

import std/[math, strformat]
import nim_physics/math/[vec3, mat3]
import nim_physics/integrators

# ============================================================================
# Part 1: Singularity-free Signed-Atan2 Dihedral Bending (Bridson 2003 / Tamstorf-Grinspun 2013)
# ============================================================================
# Hinge topology: shared edge e = p1 - p0, opposite vertices p2 (tri 0: p0,p1,p2) and p3 (tri 1: p1,p0,p3).
# Normals: n1 = (p1 - p0) x (p2 - p0), n2 = (p0 - p1) x (p3 - p1) = -(e x (p3 - p0)).
# Note: when flat (p0,p1,p2,p3 coplanar with p2,p3 on opposite sides of e), n1 and n2 point in the SAME direction!
# Signed dihedral angle theta in (-pi, pi]:
#   cos(theta) = dot(n1_hat, n2_hat)
#   sin(theta) = dot(cross(n1_hat, n2_hat), e_hat)
#   theta = atan2(sin(theta), cos(theta))
# Exact geometric gradients (Bridson et al. 2003; no 1/sqrt(1-d^2) singularity anywhere!):
#   grad_{p2} theta = -|e| / |n1|^2 * n1
#   grad_{p3} theta = -|e| / |n2|^2 * n2   (Wait: check sign carefully via FD!)

proc signedDihedralAngleAndGrad[T: SomeFloat](
  p0, p1, p2, p3: Vec3[T]
): tuple[valid: bool, theta: T, g0, g1, g2, g3: Vec3[T]] =
  let e = p1 - p0
  let eLenSq = e.lengthSq()
  if eLenSq <= T(1e-24):
    return (false, T(0), zeroVec3[T](), zeroVec3[T](), zeroVec3[T](), zeroVec3[T]())
  let eLen = sqrt(eLenSq)
  let eHat = e * (T(1) / eLen)

  # n1 = (p1 - p0) x (p2 - p0), n2 = (p3 - p0) x (p1 - p0)
  # When flat with p2 on +left and p3 on -right of e, both n1 and n2 point +up!
  let a = p2 - p0
  let b = p3 - p0
  let n1 = cross(e, a)
  let n2 = cross(b, e)
  let n1Sq = n1.lengthSq()
  let n2Sq = n2.lengthSq()
  if n1Sq <= T(1e-24) or n2Sq <= T(1e-24):
    return (false, T(0), zeroVec3[T](), zeroVec3[T](), zeroVec3[T](), zeroVec3[T]())

  let n1Hat = n1 * (T(1) / sqrt(n1Sq))
  let n2Hat = n2 * (T(1) / sqrt(n2Sq))
  let sinT = dot(cross(n1Hat, n2Hat), eHat)
  let cosT = dot(n1Hat, n2Hat)
  let theta = arctan2(sinT, cosT)

  # Exact geometric gradients of theta = atan2(dot(n1_hat x n2_hat, e_hat), dot(n1_hat, n2_hat)):
  # Rotating p2 around e in direction +n1 rotates n1_hat away from n2_hat -> check sign:
  # d(theta)/dp2 = -(eLen / n1Sq) * n1  or  +(eLen / n1Sq) * n1
  # Let's derive:
  # If e = (1,0,0), p0=(0,0,0), p1=(1,0,0), p2=(0,1,0), p3=(0,-1,0):
  # n1 = (1,0,0)x(0,1,0) = (0,0,1), n2 = (0,-1,0)x(1,0,0) = (0,0,1).
  # Move p2 slightly to +z: p2=(0,1,eps) -> n1=(0,-eps,1), n1_hat x n2_hat = (0,-eps,1)x(0,0,1) = (-eps,0,0).
  # dot((-eps,0,0), (1,0,0)) = -eps => theta decreases! So d(theta)/dp2 = -(eLen / n1Sq) * n1.
  # Move p3 slightly to +z: p3=(0,-1,eps) -> n2=(0,-eps,1)?? Wait: (0,-1,eps)x(1,0,0) = (0,eps,1).
  # n1_hat x n2_hat = (0,0,1)x(0,eps,1) = (-eps,0,0) -> dot = -eps => theta decreases!
  # So d(theta)/dp3 = -(eLen / n2Sq) * n2 as well!
  # For p0 and p1 (using sum of gradients = 0 and torque = 0):
  #   p2 - p0 = a, p2 - p1 = a - e
  #   g0 = (dot(p1 - p2, e) / eLenSq) * (-g2) + (dot(p1 - p3, e) / eLenSq) * (-g3) -- Wait:
  #   By barycentric projection of p2 onto line (p0,p1): u2 = dot(p2 - p0, e)/eLenSq.
  #   Torque balance around p0 along e: (p1 - p0) x g1 + (p2 - p0) x g2 + (p3 - p0) x g3 = 0
  #   With g0 + g1 + g2 + g3 = 0:
  #   g1 = -u2 * g2 - u3 * g3
  #   g0 = -(1 - u2) * g2 - (1 - u3) * g3
  let g2 = n1 * (-eLen / n1Sq)
  let g3 = n2 * (-eLen / n2Sq)
  let u2 = dot(a, e) / eLenSq
  let u3 = dot(b, e) / eLenSq
  let g1 = g2 * (-u2) + g3 * (-u3)
  let g0 = g2 * (u2 - T(1)) + g3 * (u3 - T(1))
  result = (true, theta, g0, g1, g2, g3)

proc testDihedral[T: SomeFloat](label: string) =
  echo "--- Dihedral Signed-Atan2 Check (", label, ") ---"
  let angles = [0.0, 1e-5, 1e-3, 0.25, 0.78539816339, 1.57079632679, 2.5, -0.78539816339]
  let eps = when T is float64: T(1e-7) else: T(1e-3)
  var maxRelErr = T(0)
  var maxSumG = T(0)
  var maxTorque = T(0)
  for ang in angles:
    # General non-orthogonal hinge (skewed vertices to test u2, u3 != 0)
    let p0 = vec3(T(0.1), T(-0.2), T(0.3))
    let p1 = vec3(T(1.3), T(0.1), T(-0.1))
    let e = (p1 - p0).normalize()
    let up = vec3(T(0), T(0), T(1))
    let left = cross(up, e).normalize()
    let nRef = cross(e, left).normalize()
    let p2 = p0 + e * T(0.35) + left * T(0.8) + nRef * T(0.0)
    # Fold p3 by angle ang around e
    let r3 = -left * T(0.9)
    let p3 = p0 + e * T(0.75) + r3 * T(cos(ang)) + nRef * T(sin(ang) * 0.9)
    let res = signedDihedralAngleAndGrad(p0, p1, p2, p3)
    let pts = [p0, p1, p2, p3]
    let gs = [res.g0, res.g1, res.g2, res.g3]
    let sumG = (res.g0 + res.g1 + res.g2 + res.g3).length()
    let torque = (cross(p0, res.g0) + cross(p1, res.g1) + cross(p2, res.g2) + cross(p3, res.g3)).length()
    if sumG > maxSumG: maxSumG = sumG
    if torque > maxTorque: maxTorque = torque
    for vi in 0..3:
      for ax in 0..2:
        var pp = pts
        var pm = pts
        if ax == 0:
          pp[vi].x += eps; pm[vi].x -= eps
        elif ax == 1:
          pp[vi].y += eps; pm[vi].y -= eps
        else:
          pp[vi].z += eps; pm[vi].z -= eps
        let tp = signedDihedralAngleAndGrad(pp[0], pp[1], pp[2], pp[3]).theta
        let tm = signedDihedralAngleAndGrad(pm[0], pm[1], pm[2], pm[3]).theta
        let fd = (tp - tm) / (T(2) * eps)
        let an = if ax == 0: gs[vi].x elif ax == 1: gs[vi].y else: gs[vi].z
        let denom = max(T(1), abs(fd))
        let rel = abs(an - fd) / denom
        if rel > maxRelErr: maxRelErr = rel
  echo fmt"  maxRelErr(FD)={maxRelErr:.3e}  max|sumG|={maxSumG:.3e}  max|torque|={maxTorque:.3e}"

  # Symmetry & angular momentum conservation on folded quad relaxation (S-5)
  var x = [
    vec3(T(0), T(-0.5), T(0)),
    vec3(T(0), T(0.5), T(0)),
    vec3(T(-0.8), T(0), T(0.5)),
    vec3(T(0.8), T(0), T(0.5)),
  ]
  var v = [zeroVec3[T](), zeroVec3[T](), zeroVec3[T](), zeroVec3[T]()]
  let invM = [T(1), T(1), T(1), T(1)]
  let dt = T(1.0 / 60.0)
  let substeps = 10
  let h = dt / T(substeps)
  let alphaTilde = T(1e-2) / (h * h) # bend compliance
  let theta0 = T(0) # flat rest angle
  for step in 0 ..< 60:
    for s in 0 ..< substeps:
      var prev = x
      for i in 0..3: x[i] = x[i] + v[i] * h
      let res = signedDihedralAngleAndGrad(x[0], x[1], x[2], x[3])
      if res.valid:
        let C = res.theta - theta0
        let gs = [res.g0, res.g1, res.g2, res.g3]
        var wSum = alphaTilde
        for i in 0..3: wSum += invM[i] * gs[i].lengthSq()
        let dl = -C / wSum
        for i in 0..3: x[i] = x[i] + gs[i] * (invM[i] * dl)
      for i in 0..3: v[i] = (x[i] - prev[i]) / h
  var com = zeroVec3[T]()
  var linP = zeroVec3[T]()
  for i in 0..3:
    com = com + x[i] * T(0.25)
    linP = linP + v[i]
  var angL = zeroVec3[T]()
  for i in 0..3:
    angL = angL + cross(x[i] - com, v[i])
  let symErr = abs(x[2].x + x[3].x) + abs(x[2].y - x[3].y) + abs(x[2].z - x[3].z)
  echo fmt"  S-5 folded quad (1s): symErr={symErr:.3e}  |P|={linP.length():.3e}  |L|={angL.length():.3e}  finalTheta={signedDihedralAngleAndGrad(x[0],x[1],x[2],x[3]).theta:.3e}"

# ============================================================================
# Part 2: Isometric Bending f32 Gradient Accuracy Check
# ============================================================================
proc cotan[T: SomeFloat](a, b: Vec3[T]): T =
  let c = cross(a, b).length()
  if c <= T(1e-24): return T(0)
  dot(a, b) / c

proc isoWeights[T: SomeFloat](p0, p1, p2, p3: Vec3[T]): tuple[Q: array[4, array[4, T]], K: array[4, T]] =
  let e0 = p1 - p0
  let e1 = p2 - p0
  let e2 = p3 - p0
  let e3 = p2 - p1
  let e4 = p3 - p1
  let c01 = cotan(e0, e1)
  let c02 = cotan(e0, e2)
  let c03 = cotan(-e0, e3)
  let c04 = cotan(-e0, e4)
  let a0 = T(0.5) * cross(e0, e1).length()
  let a1 = T(0.5) * cross(e0, e2).length()
  let scale = T(3) / (a0 + a1)
  let K = [c03 + c04, c01 + c02, -c01 - c03, -c02 - c04]
  var Q: array[4, array[4, T]]
  for i in 0..3:
    for j in 0..3:
      Q[i][j] = scale * K[i] * K[j]
  (Q, K)

proc testIsometricF32() =
  echo "--- Isometric Bending f32 vs f64 Exact Gradient Check ---"
  let p0d = vec3(0.0, 0.0, 0.0)
  let p1d = vec3(1.0, 0.0, 0.0)
  let p2d = vec3(0.5, 1.0, 0.02)
  let p3d = vec3(0.5, -1.0, 0.02)
  let (Qd, _) = isoWeights(p0d, p1d, p2d, p3d)
  let (Qf, _) = isoWeights(vec3(0.0'f32,0,0), vec3(1.0'f32,0,0), vec3(0.5'f32,1,0.02'f32), vec3(0.5'f32,-1,0.02'f32))
  let ptsD = [p0d, p1d, p2d, p3d]
  let ptsF = [vec3(0.0'f32,0,0), vec3(1.0'f32,0,0), vec3(0.5'f32,1,0.02'f32), vec3(0.5'f32,-1,0.02'f32)]
  var maxGradDiff = 0.0
  for i in 0..3:
    var gd = zeroVec3[float64]()
    var gf = zeroVec3[float32]()
    for j in 0..3:
      gd = gd + ptsD[j] * Qd[i][j]
      gf = gf + ptsF[j] * Qf[i][j]
    let diff = (vec3(float64(gf.x), float64(gf.y), float64(gf.z)) - gd).length()
    if diff > maxGradDiff: maxGradDiff = diff
  # Also check FD in f32 at eps = 1e-6 vs 1e-3 for C = 0.5 * sum_ij Q_ij dot(x_i, x_j)
  proc evalC(pts: array[4, Vec3[float32]], Q: array[4, array[4, float32]]): float32 =
    var s = 0.0'f32
    for i in 0..3:
      for j in 0..3:
        s += Q[i][j] * dot(pts[i], pts[j])
    0.5'f32 * s
  for eps in [1e-6'f32, 1e-5'f32, 1e-4'f32, 1e-3'f32]:
    var pp = ptsF; var pm = ptsF
    pp[2].z += eps; pm[2].z -= eps
    let fd = (evalC(pp, Qf) - evalC(pm, Qf)) / (2.0'f32 * eps)
    var an = 0.0'f32
    for j in 0..3: an += Qf[2][j] * ptsF[j].z
    let rel = abs(an - fd) / max(1e-6'f32, abs(an))
    echo fmt"  f32 FD eps={eps:.0e}: an={an:.6e}  fd={fd:.6e}  relErr={rel:.3e}"
  echo fmt"  f32 analytical grad vs f64 exact grad: maxDiff={maxGradDiff:.3e}"

# ============================================================================
# Part 3: Conservative vs Dissipative Force Fields
# ============================================================================
proc testForceFields[T: SomeFloat](label: string) =
  echo "--- Force Fields Check (", label, ") ---"
  # 3a) Conservative: Plummer/Kepler central attractor + 3D harmonic well
  let gm = T(1.0)
  let epsSq = T(0.01)
  let kHarm = T(0.25)
  let center = vec3(T(0), T(0), T(0))

  proc accelCons(x: Vec3[T]): Vec3[T] =
    let r = x - center
    let r2 = r.lengthSq() + epsSq
    let invR3 = T(1) / (r2 * sqrt(r2))
    r * (-gm * invR3 - kHarm)

  proc potCons(x: Vec3[T]): T =
    let r = x - center
    -gm / sqrt(r.lengthSq() + epsSq) + T(0.5) * kHarm * r.lengthSq()

  let s0 = ParticleState[T](x: vec3(T(1.5), T(0.0), T(0.2)), v: vec3(T(0.0), T(0.85), T(0.15)))
  let E0 = T(0.5) * s0.v.lengthSq() + potCons(s0.x)
  let h = T(0.01)
  let steps = 10000 # 100 s

  var sSE = s0; var maxSE = T(0)
  var sVV = s0; var maxVV = T(0)
  var sY4 = s0; var maxY4 = T(0)
  for i in 0 ..< steps:
    stepSymplecticEuler(sSE, accelCons, h)
    let eSE = abs(T(0.5) * sSE.v.lengthSq() + potCons(sSE.x) - E0) / abs(E0)
    if eSE > maxSE: maxSE = eSE

    stepVerlet(sVV, accelCons, h)
    let eVV = abs(T(0.5) * sVV.v.lengthSq() + potCons(sVV.x) - E0) / abs(E0)
    if eVV > maxVV: maxVV = eVV

    stepYoshida4(sY4, accelCons, h)
    let eY4 = abs(T(0.5) * sY4.v.lengthSq() + potCons(sY4.x) - E0) / abs(E0)
    if eY4 > maxY4: maxY4 = eY4

  echo fmt"  Conservative 100s (h=0.01): max|dE/E0| SE={maxSE:.3e}  Verlet={maxVV:.3e}  Yoshida4={maxY4:.3e}"

  # 3b) Dissipative: Quadratic aerodynamic drag + gravity -> analytical terminal velocity
  let g = T(9.81)
  let mass = T(2.0)
  let rho = T(1.225)
  let cdA = T(0.4)
  let kDrag = T(0.5) * rho * cdA # F_drag = -kDrag * |v| * v
  let vTerm = sqrt(mass * g / kDrag)
  var v = T(0)
  let dt = T(0.005)
  let tEnd = T(10.0)
  let nSteps = int(tEnd / dt)
  for i in 0 ..< nSteps:
    # Semi-implicit drag update
    let a = g - (kDrag / mass) * abs(v) * v
    v += a * dt
  let vExact = vTerm * tanh(g * tEnd / vTerm)
  let relTermErr = abs(v - vExact) / vExact
  echo fmt"  Dissipative quad-drag (10s): v={v:.6f}  vExact={vExact:.6f}  relErr={relTermErr:.3e}"

  # 3c) Buoyancy + linear fluid drag -> Archimedes equilibrium
  let rhoFluid = T(1000.0)
  let vol = T(0.004) # 4 L block
  let mBlock = T(2.5) # density 625 kg/m^3 -> 62.5% submerged
  let blockH = T(0.2) # 0.2m tall, water surface at y=0
  let yEqExact = -(mBlock / (rhoFluid * vol) - T(0.5)) * blockH # center y when bottom submerged by 0.625*H
  var y = T(0.05)
  var vy = T(0.0)
  let cDrag = T(15.0)
  for i in 0 ..< 4000:
    let subFrac = clamp((T(0) - (y - T(0.5) * blockH)) / blockH, T(0), T(1))
    let fBuoy = rhoFluid * (vol * subFrac) * g
    let fDrag = -cDrag * subFrac * vy
    let ay = (fBuoy + fDrag) / mBlock - g
    vy += ay * dt
    y += vy * dt
  echo fmt"  Buoyancy equilibrium (20s): y={y:.6f}  yExact={yEqExact:.6f}  absErr={abs(y - yEqExact):.3e}  |vy|={abs(vy):.3e}"

testDihedral[float64]("float64")
testDihedral[float32]("float32")
testIsometricF32()
testForceFields[float64]("float64")
testForceFields[float32]("float32")
