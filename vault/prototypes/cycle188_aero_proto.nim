
import std/[math, strformat]

type
  Vec3[T: SomeFloat] = object
    x, y, z: T

func v3[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} = Vec3[T](x: x, y: y, z: z)
func `+`[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func `-`[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func `*`[T: SomeFloat](s: T; a: Vec3[T]): Vec3[T] {.inline.} = v3(s * a.x, s * a.y, s * a.z)
func dot[T: SomeFloat](a, b: Vec3[T]): T {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
func cross[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)
func len[T: SomeFloat](a: Vec3[T]): T {.inline.} = sqrt(dot(a, a))

# 1. ISA 1976 Standard Atmosphere (0..20 km)
type IsaState[T: SomeFloat] = object
  temperature, pressure, density, speedOfSound, dynViscosity: T

func evalIsa1976[T: SomeFloat](altitudeM: T): IsaState[T] =
  let h = clamp(altitudeM, T(-1000.0), T(20000.0))
  const
    T0 = 288.15
    P0 = 101325.0
    L = 0.0065
    g0 = 9.80665
    Rair = 287.05287
    gammaAir = 1.4
  var temp, pres: T
  if h <= T(11000.0):
    temp = T(T0) - T(L) * h
    pres = T(P0) * pow(temp / T(T0), T(g0 / (Rair * L)))
  else:
    let t11 = T(T0 - L * 11000.0) # 216.65 K
    let p11 = T(P0) * pow(t11 / T(T0), T(g0 / (Rair * L)))
    temp = t11
    pres = p11 * exp(-T(g0 / (Rair * 216.65)) * (h - T(11000.0)))
  let rho = pres / (T(Rair) * temp)
  let a = sqrt(T(gammaAir * Rair) * temp)
  # Sutherland's law for air
  let mu = T(1.458e-6) * pow(temp, T(1.5)) / (temp + T(110.4))
  IsaState[T](temperature: temp, pressure: pres, density: rho, speedOfSound: a, dynViscosity: mu)

# 2. Smooth 360-deg Airfoil Polar (Thin-Airfoil + Viterna-Corrigan 1982)
type AirfoilPolar[T: SomeFloat] = object
  clAlpha: T      # 2D lift slope (rad^-1), default 2*pi
  alphaZero: T    # zero-lift AoA (rad)
  alphaStall: T   # positive stall AoA (rad)
  cd0: T          # zero-lift drag
  cm0: T          # quarter-chord pitching moment at zero lift
  aspectRatio: T  # finite-wing AR (used for Viterna Cd_max & Prandtl induced drag)
  oswaldE: T      # Oswald span efficiency e in (0, 1]

func evalAirfoil360[T: SomeFloat](p: AirfoilPolar[T]; alphaRad: T): tuple[cl, cd, cm: T] =
  # Wrap to (-pi, pi]
  var a = alphaRad - p.alphaZero
  while a > T(PI): a -= T(2.0 * PI)
  while a <= -T(PI): a += T(2.0 * PI)
  let signA = if a < T(0): T(-1) else: T(1)
  var absA = abs(a)
  var reversed = false
  if absA > T(0.5 * PI):
    absA = T(PI) - absA
    reversed = true

  let ar = max(p.aspectRatio, T(1.0))
  let cdMax = T(1.11) + T(0.018) * min(ar, T(50.0))
  let clAlpha3D = p.clAlpha / (T(1) + p.clAlpha / (T(PI) * p.oswaldE * ar))
  let alphaS = clamp(p.alphaStall, T(0.05), T(0.45 * PI))
  let clS = clAlpha3D * sin(alphaS)
  let cdS = p.cd0 + (clS * clS) / (T(PI) * p.oswaldE * ar)

  var clMag, cdVal: T
  if absA <= alphaS:
    clMag = clAlpha3D * sin(absA)
    cdVal = p.cd0 + (clMag * clMag) / (T(PI) * p.oswaldE * ar)
  else:
    let sinAs = sin(alphaS)
    let cosAs = cos(alphaS)
    let A = (clS - cdMax * sinAs * cosAs) * sinAs / (cosAs * cosAs)
    let B = (cdS - cdMax * sinAs * sinAs) / cosAs
    let sinA = sin(absA)
    let cosA = cos(absA)
    clMag = T(0.5) * cdMax * sin(T(2) * absA) + A * (cosA * cosA) / max(sinA, T(1e-7))
    cdVal = cdMax * sinA * sinA + B * cosA

  let clVal = (if reversed: -signA * clMag else: signA * clMag)
  # Center of pressure shifts from c/4 (attached) to c/2 (90 deg flat plate)
  let cn = clVal * cos(a) + cdVal * sin(a)
  let cpShift = T(0.25) * (sin(absA) * sin(absA)) # 0 at alpha=0, 0.25c aft of c/4 at 90 deg
  let cmVal = p.cm0 - cpShift * cn
  (cl: clVal, cd: max(cdVal, p.cd0), cm: cmVal)

# 3. Exact R. T. Jones (1940) Two-Pole State-Space Wagner Indicial Lift Lag
# phi(s) = 1 - A1*exp(-b1*s) - A2*exp(-b2*s)
# With z_k'(s) + b_k * z_k(s) = A_k * w'(s), where w(s) is 3/4-chord downwash angle.
# Defining y_k(s) = A_k * w(s) - z_k(s) gives y_k'(s) + b_k * y_k(s) = b_k * A_k * w(s),
# and alpha_eff(s) = (1 - A1 - A2)*w(s) + y1(s) + y2(s).
# For piecewise-constant w over ds: exact exponential update is:
#   y_k(s + ds) = e_k * y_k(s) + A_k * (1 - e_k) * w
# Step response from y_k(0) = 0 to w = 1 gives:
#   alpha_eff(s) = 0.5 + 0.165*(1 - e^{-0.0455 s}) + 0.335*(1 - e^{-0.3 s})
#                = 1 - 0.165*e^{-0.0455 s} - 0.335*e^{-0.3 s}  (EXACT!)
type WagnerState[T: SomeFloat] = object
  y1, y2: T

func stepWagner[T: SomeFloat](st: var WagnerState[T]; alpha34, ds: T): T =
  const
    A1 = 0.165
    b1 = 0.0455
    A2 = 0.335
    b2 = 0.300
  if ds > T(0):
    let e1 = exp(-T(b1) * ds)
    let e2 = exp(-T(b2) * ds)
    st.y1 = e1 * st.y1 + T(A1) * (T(1) - e1) * alpha34
    st.y2 = e2 * st.y2 + T(A2) * (T(1) - e2) * alpha34
  T(1.0 - A1 - A2) * alpha34 + st.y1 + st.y2

# 4. Morrison (2013) Smooth Sphere Drag Correlation + Robins-Magnus
func morrisonSphereCd[T: SomeFloat](re: T): T =
  let r = max(re, T(1e-6))
  let t1 = T(24.0) / r
  let t2 = (T(2.6) * (r / T(5.0))) / (T(1.0) + pow(r / T(5.0), T(1.52)))
  let u = r / T(2.63e5)
  let t3 = if u <= T(1.0):
    (T(0.411) * pow(u, T(0.06))) / (T(1.0) + pow(u, T(8.0)))
  else:
    (T(0.411) * pow(u, T(-7.94))) / (T(1.0) + pow(u, T(-8.0)))
  let t4 = (T(0.25) * (r / T(1.0e6))) / (T(1.0) + (r / T(1.0e6)))
  t1 + t2 + t3 + t4

# 5. BEMT Hover Rotor (Prandtl tip loss + Cheeseman-Bennett ground effect)
func evalHoverRotorBemt[T: SomeFloat](
  numBlades: int; radius, rHub, chord, theta0, thetaTwist, omega, rho, groundZ: T;
  nRadial: int = 24
): tuple[thrust, torque, power, fm, viIdeal, igeRatio: T] =
  let dr = (radius - rHub) / T(nRadial)
  var Tsum = T(0)
  var Qsum = T(0)
  let clAlpha = T(2.0 * PI)
  let cd0 = T(0.012)
  for i in 0 ..< nRadial:
    let r = rHub + (T(i) + T(0.5)) * dr
    let rNorm = r / radius
    let theta = theta0 + thetaTwist * rNorm
    let sigmaLocal = T(numBlades) * chord / (T(2.0 * PI) * r)
    # Fixed-point / damped iteration for hover inflow lambda = vi / (omega * R) with Prandtl F
    var lam = T(0.05)
    for _ in 0 ..< 40:
      let phi = arctan2(lam, max(rNorm, T(1e-4)))
      let sinPhi = max(sin(phi), T(1e-5))
      let fTip = T(0.5) * T(numBlades) * (T(1) - rNorm) / max(rNorm * sinPhi, T(1e-5))
      let F = max(T(2.0 / PI) * arccos(clamp(exp(-min(fTip, T(40.0))), T(0), T(1))), T(1e-3))
      # Quadratic BEMT hover equation: lam = (sigma*clAlpha/(16*F)) * (sqrt(1 + 32*F*theta*rNorm/(sigma*clAlpha)) - 1)
      let c1 = sigmaLocal * clAlpha / (T(16.0) * F)
      let disc = max(T(1.0) + T(32.0) * F * max(theta, T(0)) * rNorm / max(sigmaLocal * clAlpha, T(1e-9)), T(0))
      let lamNew = c1 * (sqrt(disc) - T(1.0))
      lam = T(0.5) * lam + T(0.5) * lamNew
    let vT = omega * r
    let vA = lam * omega * radius
    let vSq = vT * vT + vA * vA
    let phi = arctan2(vA, max(vT, T(1e-6)))
    let alpha = theta - phi
    let cl = clAlpha * sin(alpha)
    let cd = cd0 + T(0.02) * alpha * alpha
    let dL = T(0.5) * rho * vSq * chord * cl * dr
    let dD = T(0.5) * rho * vSq * chord * cd * dr
    let dT = T(numBlades) * (dL * cos(phi) - dD * sin(phi))
    let dQ = T(numBlades) * (dL * sin(phi) + dD * cos(phi)) * r
    Tsum += dT
    Qsum += dQ

  # Cheeseman-Bennett (1955) ground effect
  var ige = T(1.0)
  if groundZ > T(0):
    let ratio = radius / (T(4.0) * max(groundZ, T(0.35) * radius))
    ige = T(1.0) / max(T(1.0) - ratio * ratio, T(0.25))
  let Tige = Tsum * ige
  let P = Qsum * omega
  let area = T(PI) * radius * radius
  let vi = sqrt(max(Tsum, T(0)) / (T(2.0) * rho * area))
  let pIdeal = Tsum * vi
  let fm = if P > T(0): pIdeal / P else: T(0)
  (thrust: Tige, torque: Qsum, power: P, fm: fm, viIdeal: vi, igeRatio: ige)

proc runAll[T: SomeFloat](label: string) =
  echo "=== ", label, " ==="
  let isa0 = evalIsa1976[T](T(0))
  let isa11 = evalIsa1976[T](T(11000))
  echo fmt"ISA(0m):    rho={isa0.density:.6f} (ref 1.225000) T={isa0.temperature:.2f} a={isa0.speedOfSound:.3f} mu={isa0.dynViscosity:.4e}"
  echo fmt"ISA(11km):  rho={isa11.density:.6f} (ref 0.363918) T={isa11.temperature:.2f} a={isa11.speedOfSound:.3f}"

  # Viterna-Corrigan C0 continuity & 90-deg flat plate check
  let polar = AirfoilPolar[T](
    clAlpha: T(2.0 * PI), alphaZero: T(0), alphaStall: T(15.0 * PI / 180.0),
    cd0: T(0.015), cm0: T(0.0), aspectRatio: T(8.0), oswaldE: T(0.85)
  )
  let pLeft = evalAirfoil360(polar, polar.alphaStall - T(1e-6))
  let pRight = evalAirfoil360(polar, polar.alphaStall + T(1e-6))
  let p90 = evalAirfoil360(polar, T(0.5 * PI))
  echo fmt"Viterna C0: dCl={abs(pRight.cl - pLeft.cl):.3e} dCd={abs(pRight.cd - pLeft.cd):.3e} | 90deg: Cl={p90.cl:.3e} Cd={p90.cd:.4f} (ref {1.11 + 0.018*8.0:.4f})"

  # Wagner step response vs exact Jones (1940) formula
  var wst = WagnerState[T](y1: T(0), y2: T(0))
  var maxWerr = T(0)
  let ds = T(0.25)
  for k in 1 .. 80:
    let s = T(k) * ds
    let num = stepWagner(wst, T(1.0), ds)
    let exact = T(1.0) - T(0.165) * exp(-T(0.0455) * s) - T(0.335) * exp(-T(0.300) * s)
    maxWerr = max(maxWerr, abs(num - exact))
  echo fmt"Wagner maxErr over s in [0, 20]: {maxWerr:.3e}"

  # Strip-theory rectangular wing roll-damping analytical check: Cl_p = -Cl_alpha / 6
  let nStrips = 32
  let span = T(10.0)
  let chord = T(1.0)
  let V0 = T(30.0)
  let pRate = T(0.05) # rad/s
  let clA = T(2.0 * PI)
  var rollMom = T(0)
  let dy = span / T(nStrips)
  for i in 0 ..< nStrips:
    let y = -T(0.5) * span + (T(i) + T(0.5)) * dy
    let dAlpha = pRate * y / V0
    let dL = T(0.5) * isa0.density * V0 * V0 * chord * dy * clA * dAlpha
    rollMom -= y * dL
  let clpNum = rollMom / (T(0.5) * isa0.density * V0 * V0 * (span * chord) * span * (pRate * span / (T(2.0) * V0)))
  let clpExact = -clA / T(6.0)
  echo fmt"Strip roll-damping Cl_p: num={clpNum:.6f} exact={clpExact:.6f} relErr={abs(clpNum - clpExact)/abs(clpExact):.3e}"

  # Morrison (2013) sphere drag check across regimes
  echo fmt"Morrison Cd: Re=1e-4->{morrisonSphereCd[T](T(1e-4)):.1f}, Re=0.1->{morrisonSphereCd[T](T(0.1)):.2f} (Stokes 240), Re=1e4->{morrisonSphereCd[T](T(1e4)):.4f}, Re=3e5->{morrisonSphereCd[T](T(3e5)):.4f}, Re=1e9->{morrisonSphereCd[T](T(1e9)):.4f}"

  # BEMT hover rotor check (R=0.5m, 2 blades, collective 10 deg, 200 rad/s)
  let rotOge = evalHoverRotorBemt[T](2, T(0.5), T(0.08), T(0.05), T(10.0 * PI / 180.0), T(0.0), T(200.0), isa0.density, T(0.0))
  let rotIge = evalHoverRotorBemt[T](2, T(0.5), T(0.08), T(0.05), T(10.0 * PI / 180.0), T(0.0), T(200.0), isa0.density, T(0.25))
  echo fmt"BEMT OGE: T={rotOge.thrust:.3f}N Q={rotOge.torque:.4f}Nm FM={rotOge.fm:.4f} vi={rotOge.viIdeal:.3f}m/s | IGE(z=R/2): ratio={rotIge.igeRatio:.4f} (exact 4/3=1.3333)"

  # 2D/3D Point-mass trimmed glider Lanchester phugoid period check: T_p = sqrt(2)*pi*V0/g
  let g = T(9.80665)
  let m = T(10.0)
  let S = T(1.5)
  let clTrim = T(0.6)
  let vTrim = sqrt(T(2.0) * m * g / (isa0.density * S * clTrim))
  let tPhugoidExact = sqrt(T(2.0)) * T(PI) * vTrim / g
  # Integrate lossless phugoid (L = 0.5*rho*V^2*S*clTrim, D = 0, gamma_0 = 0, V_0 = 1.03*vTrim)
  var V = T(1.03) * vTrim
  var gam = T(0.0)
  let dt = T(0.002)
  var prevGam = gam
  var crossings: seq[T] = @[]
  for step in 1 .. 15000:
    let t = T(step) * dt
    # RK2 midpoint
    let aV1 = -g * sin(gam)
    let aG1 = (T(0.5) * isa0.density * V * V * S * clTrim / m - g * cos(gam)) / V
    let Vm = V + T(0.5) * dt * aV1
    let gm = gam + T(0.5) * dt * aG1
    let aV2 = -g * sin(gm)
    let aG2 = (T(0.5) * isa0.density * Vm * Vm * S * clTrim / m - g * cos(gm)) / Vm
    prevGam = gam
    V += dt * aV2
    gam += dt * aG2
    if prevGam < T(0) and gam >= T(0):
      let frac = -prevGam / (gam - prevGam)
      crossings.add(t - dt + frac * dt)
      if crossings.len >= 3: break
  let tPhugoidNum = crossings[2] - crossings[1]
  echo fmt"Phugoid period: V0={vTrim:.2f}m/s num={tPhugoidNum:.4f}s Lanchester={tPhugoidExact:.4f}s relErr={abs(tPhugoidNum - tPhugoidExact)/tPhugoidExact:.3e}"

runAll[float64]("float64")
runAll[float32]("float32")
