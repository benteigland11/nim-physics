## Cycle 172 (Slot 0) Live Prototype — 3D Electromagnetics & Magneto-Mechanical Dynamics
## Verifies:
##   1. AGM Complete Elliptic Integrals K(m), E(m) + Exact Off-Axis Circular Loop vs 1024-seg Hanson-Hirshman Biot-Savart + div(B)=0, curl(B)=0
##   2. Softened 3D Dipole-Dipole exact F = -grad U, tau = m x B, Newton 3rd law, exact linear+angular momentum conservation
##   3. Volume-preserving Boris & Relativistic Higuera-Cary (2017) pushers: 100k-step cyclotron energy bound, E x B drift, Magnetic Mirror trap (adiabatic mu)
##   4. Thin-sheet Maxwell receding-image eddy-current drag & lift (arbitrary 3D dipole) vs Reitz (1970) / Saslow (1992) closed form
##   5. Conducting-sphere rotational eddy-current exponential-Euler braking (Landau-Lifshitz §59)

import std/[math, strformat]

const
  Mu0* = 4.0e-7 * PI          # Vacuum permeability [H/m = N/A^2]
  Mu0Over4Pi* = 1.0e-7        # Exact SI prefactor [T*m/A]
  SpeedOfLight* = 299792458.0 # [m/s]

type
  V3[T: SomeFloat] = object
    x, y, z: T

func v3[T: SomeFloat](x, y, z: T): V3[T] {.inline.} = V3[T](x: x, y: y, z: z)
func `+`[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func `-`[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func `-`[T: SomeFloat](a: V3[T]): V3[T] {.inline.} = v3(-a.x, -a.y, -a.z)
func `*`[T: SomeFloat](a: V3[T]; s: T): V3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func `*`[T: SomeFloat](s: T; a: V3[T]): V3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func dot[T: SomeFloat](a, b: V3[T]): T {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
func cross[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} =
  v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)
func lenSq[T: SomeFloat](a: V3[T]): T {.inline.} = dot(a, a)
func length[T: SomeFloat](a: V3[T]): T {.inline.} = sqrt(lenSq(a))

# ---------------------------------------------------------------------------
# 1. Complete Elliptic Integrals K(m), E(m) via Gauss AGM (parameter m = k^2)
# ---------------------------------------------------------------------------
func ellipticKE[T: SomeFloat](m: T): tuple[K, E: T] =
  let mc = clamp(m, T(0), T(1) - T(1e-15))
  var a = T(1)
  var b = sqrt(T(1) - mc)
  var pow2 = T(0.5)
  var acc = pow2 * mc
  for _ in 0 ..< 12:
    let an = T(0.5) * (a + b)
    let bn = sqrt(a * b)
    let cn = T(0.5) * (a - b)
    pow2 *= T(2)
    acc += pow2 * cn * cn
    a = an
    b = bn
    if abs(cn) <= T(1e-16) * a:
      break
  let K = T(PI) / (T(2) * a)
  let E = K * (T(1) - acc)
  (K: K, E: E)

# ---------------------------------------------------------------------------
# 2. Biot-Savart: Hanson & Hirshman (2002) Filament Segment + Circular Loop
# ---------------------------------------------------------------------------
func biotSavartSegment[T: SomeFloat](
  r, p1, p2: V3[T];
  current: T;
  coreRadius: T = T(0);
): V3[T] =
  let seg = p2 - p1
  let L = length(seg)
  if L <= T(1e-15) or current == T(0):
    return v3(T(0), T(0), T(0))
  let eHat = seg * (T(1) / L)
  let RiVec = r - p1
  let RfVec = r - p2
  let Ri = length(RiVec)
  let Rf = length(RfVec)
  let sumR = Ri + Rf
  let denom = Ri * Rf * (sumR * sumR - L * L + T(4) * coreRadius * coreRadius)
  if denom <= T(1e-30):
    return v3(T(0), T(0), T(0))
  let factor = T(Mu0Over4Pi) * current * (T(2) * L * sumR) / denom
  cross(eHat, RiVec) * factor

func biotSavartCircularLoop[T: SomeFloat](
  r, center, axisUnit: V3[T];
  radius, current: T;
  coreRadius: T = T(1e-9);
): V3[T] =
  if radius <= T(0) or current == T(0):
    return v3(T(0), T(0), T(0))
  let rel = r - center
  let z = dot(rel, axisUnit)
  let rhoVec = rel - axisUnit * z
  let rho = length(rhoVec)
  let a = radius
  let a2 = a * a
  let z2 = z * z
  if rho <= T(1e-8) * a:
    let d2 = a2 + z2 + coreRadius * coreRadius
    let invD = T(1) / sqrt(d2)
    let invD3 = invD * invD * invD
    let invD5 = invD3 * invD * invD
    let Bz = T(0.5 * Mu0) * current * a2 * invD3
    let BrhoOverRho = T(0.75 * Mu0) * current * a2 * z * invD5
    return axisUnit * Bz + rhoVec * BrhoOverRho
  let r2sum = a2 + rho * rho + z2
  let alpha2 = max(r2sum - T(2) * a * rho, coreRadius * coreRadius)
  let beta2 = r2sum + T(2) * a * rho
  let beta = sqrt(beta2)
  let m = (T(4) * a * rho) / beta2
  let (K, E) = ellipticKE(m)
  let pref = T(Mu0 / (2.0 * PI)) * current / (alpha2 * beta)
  let Bz = pref * ((a2 - rho * rho - z2) * E + alpha2 * K)
  let Brho = pref * (z / rho) * (r2sum * E - alpha2 * K)
  let rhoHat = rhoVec * (T(1) / rho)
  axisUnit * Bz + rhoHat * Brho

# ---------------------------------------------------------------------------
# 3. Exact Softened 3D Magnetic Dipole-Dipole Interaction (Yung et al. 1998)
# ---------------------------------------------------------------------------
type
  DipolePairResult[T: SomeFloat] = object
    energy: T
    forceOnJ: V3[T]
    torqueOnI: V3[T]
    torqueOnJ: V3[T]

func dipolePairInteract[T: SomeFloat](
  xi, mi, xj, mj: V3[T];
  softening: T = T(0);
): DipolePairResult[T] =
  let r = xj - xi
  let s2 = lenSq(r) + softening * softening
  if s2 <= T(1e-30):
    return DipolePairResult[T]()
  let invS = T(1) / sqrt(s2)
  let invS2 = invS * invS
  let invS5 = invS2 * invS2 * invS
  let cm = T(Mu0Over4Pi)
  let miDotMj = dot(mi, mj)
  let miDotR = dot(mi, r)
  let mjDotR = dot(mj, r)
  let U = cm * invS5 * (s2 * miDotMj - T(3) * miDotR * mjDotR)
  let F = (
    r * miDotMj +
    mi * mjDotR +
    mj * miDotR -
    r * (T(5) * miDotR * mjDotR * invS2)
  ) * (T(3) * cm * invS5)
  let BiAtJ = (r * (T(3) * miDotR) - mi * s2) * (cm * invS5)
  let BjAtI = (r * (T(3) * mjDotR) - mj * s2) * (cm * invS5)
  DipolePairResult[T](
    energy: U,
    forceOnJ: F,
    torqueOnI: cross(mi, BjAtI),
    torqueOnJ: cross(mj, BiAtJ),
  )

# ---------------------------------------------------------------------------
# 4. Volume-Preserving Boris Pusher & Relativistic Higuera-Cary (2017) Pusher
# ---------------------------------------------------------------------------
proc stepBoris[T: SomeFloat](
  x, v: var V3[T];
  qOverM, dt: T;
  E, B: V3[T];
) =
  let qmHalf = qOverM * T(0.5) * dt
  let vMinus = v + E * qmHalf
  let tVec = B * qmHalf
  let tSq = lenSq(tVec)
  let sVec = tVec * (T(2) / (T(1) + tSq))
  let vPrime = vMinus + cross(vMinus, tVec)
  let vPlus = vMinus + cross(vPrime, sVec)
  v = vPlus + E * qmHalf
  x = x + v * dt

proc stepHigueraCary[T: SomeFloat](
  x, u: var V3[T];
  qOverM, dt: T;
  E, B: V3[T];
) =
  let c = T(SpeedOfLight)
  let invC2 = T(1) / (c * c)
  let qmHalf = qOverM * T(0.5) * dt
  let uMinus = u + E * qmHalf
  let gammaMinusSq = T(1) + lenSq(uMinus) * invC2
  let tau = B * qmHalf
  let tauSq = lenSq(tau)
  let uStar = dot(uMinus, tau) / c
  let sigma = gammaMinusSq - tauSq
  let gammaNew = sqrt(T(0.5) * (sigma + sqrt(sigma * sigma + T(4) * (tauSq + uStar * uStar))))
  let tVec = tau * (T(1) / gammaNew)
  let s = T(1) / (T(1) + lenSq(tVec))
  let uPlus = (uMinus + tVec * dot(uMinus, tVec) + cross(uMinus, tVec)) * s
  u = uPlus + E * qmHalf + cross(uPlus, tVec)
  let gammaEnd = sqrt(T(1) + lenSq(u) * invC2)
  x = x + u * (dt / gammaEnd)

# ---------------------------------------------------------------------------
# 5. Thin-Sheet Maxwell Receding-Image Eddy Currents (Saslow 1992 / Reitz 1970)
# ---------------------------------------------------------------------------
const GL8_X = [
  0.019855071751231884, 0.10166676129318663, 0.23723379504183550, 0.40828267875217509,
  0.59171732124782491,  0.76276620495816450, 0.89833323870681337, 0.98014492824876812
]
const GL8_W = [
  0.05061426814518813, 0.11119051722668723, 0.15685332293894364, 0.18134189168918099,
  0.18134189168918099, 0.15685332293894364, 0.11119051722668723, 0.05061426814518813
]

func eddyForceThinSheet[T: SomeFloat](
  m: V3[T];
  z: T;
  vPar: V3[T];
  v0: T;
): tuple[force, torque: V3[T]] =
  if z <= T(1e-9) or v0 <= T(0):
    return (force: v3(T(0), T(0), T(0)), torque: v3(T(0), T(0), T(0)))
  let mMirror = v3(m.x, m.y, -m.z)
  let xSrc = v3(T(0), T(0), T(2) * z)
  let base = dipolePairInteract(v3(T(0), T(0), T(0)), mMirror, xSrc, m)
  let wVec = vPar * (T(1) / v0)
  var sumF = v3(T(0), T(0), T(0))
  var sumTau = v3(T(0), T(0), T(0))
  let eps = when T is float64: T(1e-6) * (T(2) * z) else: T(1e-3) * (T(2) * z)
  for sub in 0 ..< 2:
    let a0 = T(sub) * T(0.5)
    for k in 0 ..< 8:
      let s = a0 + T(0.5) * T(GL8_X[k])
      let wGL = T(0.5) * T(GL8_W[k])
      let omS = T(1) - s
      let u = s / omS
      let duds = T(1) / (omS * omS)
      let r = v3(wVec.x * u, wVec.y * u, T(1) + u) * (T(2) * z)
      let rp = v3(r.x, r.y, r.z + eps)
      let rm = v3(r.x, r.y, r.z - eps)
      let fp = dipolePairInteract(v3(T(0), T(0), T(0)), mMirror, rp, m)
      let fm = dipolePairInteract(v3(T(0), T(0), T(0)), mMirror, rm, m)
      let dFdZ = (fp.forceOnJ - fm.forceOnJ) * (T(1) / (T(2) * eps))
      let dTdZ = (fp.torqueOnJ - fm.torqueOnJ) * (T(1) / (T(2) * eps))
      let weight = wGL * duds * (T(2) * z)
      sumF = sumF + dFdZ * weight
      sumTau = sumTau + dTdZ * weight
  (force: base.forceOnJ + sumF, torque: base.torqueOnJ + sumTau)

func eddyTorqueConductingSphereExpEuler[T: SomeFloat](
  omega: V3[T];
  B: V3[T];
  sigma, radius, inertia, dt: T;
): V3[T] =
  let b2 = lenSq(B)
  if b2 <= T(1e-30) or inertia <= T(0) or sigma <= T(0) or radius <= T(0):
    return omega
  let r5 = radius * radius * radius * radius * radius
  let rate = (T(PI) / T(15)) * sigma * r5 * b2 / inertia
  let bHat = B * (T(1) / sqrt(b2))
  let wPar = bHat * dot(omega, bHat)
  let wPerp = omega - wPar
  wPar + wPerp * exp(-rate * dt)

# ===========================================================================
# VERIFICATION SUITE
# ===========================================================================
proc runSuite[T: SomeFloat](label: string) =
  echo "============================================================"
  echo "SUITE: ", label
  echo "============================================================"

  # 1. Biot-Savart Circular Loop (AGM) vs 1024-seg Hanson-Hirshman Polygon + div/curl
  let Rloop = T(0.25)
  let Iloop = T(15.0)
  let center = v3(T(0), T(0), T(0))
  let axis = v3(T(0), T(0), T(1))
  let testPt = v3(T(0.13), T(-0.09), T(0.19))
  let B_loop = biotSavartCircularLoop(testPt, center, axis, Rloop, Iloop)
  var B_poly = v3(T(0), T(0), T(0))
  const Nseg = 1024
  for i in 0 ..< Nseg:
    let th1 = T(2.0 * PI * float64(i) / float64(Nseg))
    let th2 = T(2.0 * PI * float64(i + 1) / float64(Nseg))
    let p1 = v3(Rloop * cos(th1), Rloop * sin(th1), T(0))
    let p2 = v3(Rloop * cos(th2), Rloop * sin(th2), T(0))
    B_poly = B_poly + biotSavartSegment(testPt, p1, p2, Iloop)
  let relLoopErr = length(B_loop - B_poly) / length(B_loop)
  let zTest = T(0.3)
  let B_onAxis = biotSavartCircularLoop(v3(T(0), T(0), zTest), center, axis, Rloop, Iloop)
  let B_exactZ = T(0.5 * Mu0) * Iloop * Rloop * Rloop / pow(Rloop * Rloop + zTest * zTest, T(1.5))
  let onAxisErr = abs(B_onAxis.z - B_exactZ) / B_exactZ
  let hDiff = when T is float64: T(1e-6) else: T(1e-4)
  let dBdx = (biotSavartCircularLoop(testPt + v3(hDiff, T(0), T(0)), center, axis, Rloop, Iloop) -
              biotSavartCircularLoop(testPt - v3(hDiff, T(0), T(0)), center, axis, Rloop, Iloop)) * (T(0.5) / hDiff)
  let dBdy = (biotSavartCircularLoop(testPt + v3(T(0), hDiff, T(0)), center, axis, Rloop, Iloop) -
              biotSavartCircularLoop(testPt - v3(T(0), hDiff, T(0)), center, axis, Rloop, Iloop)) * (T(0.5) / hDiff)
  let dBdz = (biotSavartCircularLoop(testPt + v3(T(0), T(0), hDiff), center, axis, Rloop, Iloop) -
              biotSavartCircularLoop(testPt - v3(T(0), T(0), hDiff), center, axis, Rloop, Iloop)) * (T(0.5) / hDiff)
  let divB = abs(dBdx.x + dBdy.y + dBdz.z) / (length(B_loop) / Rloop)
  let curlB = length(v3(dBdy.z - dBdz.y, dBdz.x - dBdx.z, dBdx.y - dBdy.x)) / (length(B_loop) / Rloop)
  echo fmt"[1] Loop AGM vs 1024-seg relErr={float64(relLoopErr):.3e} | onAxisErr={float64(onAxisErr):.3e} | divB={float64(divB):.3e} | curlB={float64(curlB):.3e}"

  # 2. Softened Dipole-Dipole: F = -grad U, Newton 3rd law, exact Angular Momentum Conservation
  let xi = v3(T(0.1), T(-0.2), T(0.3))
  let xj = v3(T(0.45), T(0.15), T(-0.05))
  let mi = v3(T(1.2), T(-0.5), T(0.8))
  let mj = v3(T(-0.4), T(1.1), T(0.6))
  let epsSoft = T(0.05)
  let dip = dipolePairInteract(xi, mi, xj, mj, epsSoft)
  let dipRev = dipolePairInteract(xj, mj, xi, mi, epsSoft)
  let newton3Err = length(dip.forceOnJ + dipRev.forceOnJ) / length(dip.forceOnJ)
  let angMomRes = length(cross(xj - xi, dip.forceOnJ) + dip.torqueOnI + dip.torqueOnJ) /
                  (length(dip.torqueOnI) + length(dip.torqueOnJ))
  let hd = when T is float64: T(1e-6) else: T(1e-4)
  let fxFD = -(dipolePairInteract(xi, mi, xj + v3(hd, T(0), T(0)), mj, epsSoft).energy -
               dipolePairInteract(xi, mi, xj - v3(hd, T(0), T(0)), mj, epsSoft).energy) / (T(2) * hd)
  let fyFD = -(dipolePairInteract(xi, mi, xj + v3(T(0), hd, T(0)), mj, epsSoft).energy -
               dipolePairInteract(xi, mi, xj - v3(T(0), hd, T(0)), mj, epsSoft).energy) / (T(2) * hd)
  let fzFD = -(dipolePairInteract(xi, mi, xj + v3(T(0), T(0), hd), mj, epsSoft).energy -
               dipolePairInteract(xi, mi, xj - v3(T(0), T(0), hd), mj, epsSoft).energy) / (T(2) * hd)
  let gradErr = length(dip.forceOnJ - v3(fxFD, fyFD, fzFD)) / length(dip.forceOnJ)
  echo fmt"[2] Dipole-Dipole (soft={float64(epsSoft)}): gradErr={float64(gradErr):.3e} | newton3={float64(newton3Err):.3e} | angMom={float64(angMomRes):.3e}"

  # 3a. Boris 100k-step Cyclotron Energy Bound + Exact E x B Drift
  let qm = T(10.0)
  let B0 = v3(T(0), T(0), T(2.0))
  let dtC = T(0.005)
  var xC = v3(T(0), T(0), T(0))
  var vC = v3(T(3.0), T(0), T(1.0))
  let e0 = T(0.5) * lenSq(vC)
  var maxRelDE = T(0)
  for _ in 0 ..< 100_000:
    stepBoris(xC, vC, qm, dtC, v3(T(0), T(0), T(0)), B0)
    let relDE = abs(T(0.5) * lenSq(vC) - e0) / e0
    if relDE > maxRelDE: maxRelDE = relDE
  var xD = v3(T(0), T(0), T(0))
  var vD = v3(T(1.0), T(0), T(0))
  let Ed = v3(T(0), T(2.0), T(0))
  for _ in 0 ..< 1000:
    stepBoris(xD, vD, qm, dtC, Ed, B0)
  let driftErr = length(vD - v3(T(1.0), T(0), T(0)))

  # 3b. Relativistic Higuera-Cary exact E x B drift at v_d = 0.5 c
  let cVal = T(SpeedOfLight)
  let Brel = v3(T(0), T(0), T(1.0))
  let Erel = v3(T(0), T(0.5) * cVal, T(0))
  let gamma0 = T(1) / sqrt(T(1) - T(0.25))
  var xR = v3(T(0), T(0), T(0))
  var uR = v3(gamma0 * T(0.5) * cVal, T(0), T(0))
  let uR0 = uR
  for _ in 0 ..< 1000:
    stepHigueraCary(xR, uR, T(1.0e8), T(1e-10), Erel, Brel)
  let relDriftErr = length(uR - uR0) / length(uR0)

  # 3c. Magnetic Mirror / Bottle Trap (two coaxial circular loops at z = +-0.5 m)
  let loopZ = T(0.5)
  let loopR = T(0.25)
  let loopI = T(5000.0)
  let Bmid = length(biotSavartCircularLoop(v3(T(0), T(0), T(0)), v3(T(0), T(0), -loopZ), axis, loopR, loopI) +
                    biotSavartCircularLoop(v3(T(0), T(0), T(0)), v3(T(0), T(0),  loopZ), axis, loopR, loopI))
  let Bmax = length(biotSavartCircularLoop(v3(T(0), T(0), loopZ), v3(T(0), T(0), -loopZ), axis, loopR, loopI) +
                    biotSavartCircularLoop(v3(T(0), T(0), loopZ), v3(T(0), T(0),  loopZ), axis, loopR, loopI))
  let mirrorRatio = Bmax / Bmid
  var xM = v3(T(0.01), T(0), T(0))
  var vM = v3(T(0), T(2.0) * sin(T(PI / 3.0)), T(2.0) * cos(T(PI / 3.0)))
  let qmMirror = T(1.0e4)
  let dtM = T(2e-5)
  var bounces = 0
  var prevVz = vM.z
  var maxZ = T(0)
  let eM0 = T(0.5) * lenSq(vM)
  var maxRelEM = T(0)
  for _ in 0 ..< 40_000:
    let Bm = biotSavartCircularLoop(xM, v3(T(0), T(0), -loopZ), axis, loopR, loopI) +
             biotSavartCircularLoop(xM, v3(T(0), T(0),  loopZ), axis, loopR, loopI)
    stepBoris(xM, vM, qmMirror, dtM, v3(T(0), T(0), T(0)), Bm)
    if prevVz * vM.z < T(0): inc bounces
    prevVz = vM.z
    if abs(xM.z) > maxZ: maxZ = abs(xM.z)
    let rE = abs(T(0.5) * lenSq(vM) - eM0) / eM0
    if rE > maxRelEM: maxRelEM = rE
  echo fmt"[3] Boris 100k maxRelDE={float64(maxRelDE):.3e} | ExB err={float64(driftErr):.3e} | HC relExB={float64(relDriftErr):.3e} | Mirror R={float64(mirrorRatio):.2f} bounces={bounces} maxZ={float64(maxZ):.3f} maxRelE={float64(maxRelEM):.3e}"

  # 4. Thin-Sheet Maxwell Receding-Image Eddy Currents vs Reitz (1970)
  let mVert = v3(T(0), T(0), T(2.5))
  let zH = T(0.03)
  let v0 = T(5.0)
  let FLinf = T(3.0 * Mu0) * lenSq(mVert) / (T(32.0 * PI) * pow(zH, T(4)))
  for ratio in [0.2, 1.0, 5.0, 50.0]:
    let v = T(ratio) * v0
    let res = eddyForceThinSheet(mVert, zH, v3(v, T(0), T(0)), v0)
    let w = T(ratio)
    let flReitz = FLinf * (T(1) - T(1) / sqrt(T(1) + w * w))
    let fdOverFl = -res.force.x / res.force.z
    echo fmt"[4] ThinSheet v/v0={ratio:4.1f}: FL/FLinf={float64(res.force.z / FLinf):.6f} (1-1/sqrt={float64(flReitz / FLinf):.6f}) | FD/FLinf={float64(-res.force.x / FLinf):.6f} | FD/FL={float64(fdOverFl):.6f} (v0/v={1.0/ratio:.6f})"

  # 5. Conducting Sphere Exponential-Euler Braking (Landau-Lifshitz §59)
  let sigmaCu = T(5.8e7)
  let rSph = T(0.02)
  let massSph = T(0.3)
  let I_sph = T(0.4) * massSph * rSph * rSph
  let B_sph = v3(T(0), T(0), T(0.5))
  let w0 = v3(T(10.0), T(0), T(7.0))
  let dtS = T(0.01)
  var wCur = w0
  for _ in 0 ..< 100:
    wCur = eddyTorqueConductingSphereExpEuler(wCur, B_sph, sigmaCu, rSph, I_sph, dtS)
  let tTot = T(100) * dtS
  let tauDecay = I_sph / ((T(PI) / T(15)) * sigmaCu * pow(rSph, T(5)) * lenSq(B_sph))
  let wPerpExact = T(10.0) * exp(-tTot / tauDecay)
  let errPerp = abs(wCur.x - wPerpExact) / max(wPerpExact, T(1e-12))
  let errPar = abs(wCur.z - T(7.0)) / T(7.0)
  echo fmt"[5] Sphere Eddy: tau={float64(tauDecay):.4f}s | errPerp={float64(errPerp):.3e} | errPar={float64(errPar):.3e}"

runSuite[float64]("float64")
runSuite[float32]("float32")
