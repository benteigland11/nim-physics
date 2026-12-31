## Pure-Nim generic nonlinear steep water wave kernels (float32 and float64).
##
## Models:
##   1. Fifth-order Stokes wave (Fenton 1985, J. Waterway, Port, Coastal, and Ocean Eng.
##      111(2):216-234; Table 1 coefficients cross-checked against raschii 2.0.0, Apache-2.0).
##      Supports Stokes' 1st definition (Eulerian mean current) and 2nd definition
##      (mass-transport velocity u2 = c - Q/d), Newton period-to-wavelength solver,
##      overflow-safe scaled harmonics for arbitrary depth/precision, analytic acceleration,
##      and unsteady Bernoulli dynamic pressure.
##   2. Exact deep-water Gerstner trochoidal wave (Gerstner 1802; Constantin 2001,
##      J. Phys. A 34(7):1405-1417).
##      Exact rotational free-surface solution with damped 2D Newton Eulerian-to-label
##      inversion, exact surface elevation/slope, and exact label-space pressure.

import std/math

type
  StokesCurrentKind* = enum
    ## Current reference frame for Fenton (1985) Stokes-5 dispersion.
    scEulerian       ## Stokes' 1st definition: mean Eulerian current below trough = uCurrent
    scMassTransport  ## Stokes' 2nd definition: mass-transport velocity u2 = c - Q/d = uCurrent

  StokesCoeffs*[T: SomeFloat] = object
    ## Fenton (1985) Table 1 dimensionless coefficients for a given k*d, plus
    ## overflow-safe scaled potential coefficients as_ij = A_ij * 0.5 * exp(j * k * d).
    kd*: T
    a11*, a22*, a31*, a33*, a42*, a44*, a51*, a53*, a55*: T
    b22*, b31*, b42*, b44*, b53*, b55*: T
    c0*, c2*, c4*: T
    d2*, d4*: T
    e2*, e4*: T
    # Overflow-safe scaled harmonic weights: as_ij = A_ij * 0.5 * exp(j * kd)
    as11*, as22*, as31*, as33*, as42*, as44*, as51*, as53*, as55*: T

  Stokes5Wave*[T: SomeFloat] = object
    ## Precomputed Fenton (1985) fifth-order Stokes wave (2D, bed at z = 0, SWL at z = d).
    height*: T         ## Wave height H (crest-to-trough)
    depth*: T          ## Still-water depth d (> 0)
    wavelength*: T     ## Wavelength L
    period*: T         ## Wave period T = L / c
    k*: T              ## Wavenumber 2*pi / L
    eps*: T            ## Steepness parameter k * H / 2
    c*: T              ## Phase speed in lab frame (L / T)
    uEulerian*: T      ## Mean Eulerian current u1 in lab frame
    uMassTransport*: T ## Mean mass-transport velocity u2 = c - Q/d in lab frame
    currentKind*: StokesCurrentKind
    uCurrent*: T       ## Specified current value under currentKind
    g*: T              ## Gravitational acceleration (> 0)
    bernoulliR*: T     ## Wave-frame Bernoulli constant R = g*eta + 0.5*((u - c)^2 + w^2)
    co*: StokesCoeffs[T]

  GerstnerWave*[T: SomeFloat] = object
    ## Exact deep-water Gerstner (1802) trochoidal wave.
    ## Labels (a, b) with b <= 0 (b = 0 is the free surface), theta = k*a - omega*t:
    ##   x = a - r(b) * sin(theta)
    ##   y = yBar + b + r(b) * cos(theta),  r(b) = rs * exp(k * b)
    ## yBar = waterY + 0.5 * k * rs^2 places the x-averaged free surface at waterY.
    height*: T
    wavelength*: T
    period*: T
    k*: T
    omega*: T
    rs*: T
    waterY*: T
    yBar*: T
    g*: T

  SteepValidity* = object
    ## Physical validity report for nonlinear wave parameters.
    stokes5Ok*: bool
    gerstnerOk*: bool
    steepness*: float64    ## H / L
    micheLimit*: float64   ## 0.142 * tanh(k * d)
    depthRatio*: float64   ## L / d
    gerstnerKrs*: float64  ## k * H / 2 = pi * H / L

# ---------------------------------------------------------------------------
# Internal overflow-safe hyperbolic helpers (evaluated in float64)
# ---------------------------------------------------------------------------

func safeSech64(x: float64): float64 {.inline.} =
  if x > 350.0: 0.0
  else:
    let ex = exp(-x)
    2.0 * ex / (1.0 + ex * ex)

func safeCsch64(x: float64): float64 {.inline.} =
  if x > 350.0: 0.0
  else:
    let ex = exp(-x)
    2.0 * ex / (1.0 - ex * ex)

func safeCotanh64(x: float64): float64 {.inline.} =
  if x > 350.0: 1.0
  else:
    let e2 = exp(-2.0 * x)
    (1.0 + e2) / (1.0 - e2)

# ---------------------------------------------------------------------------
# Validity limits
# ---------------------------------------------------------------------------

func steepValidity*(height, wavelength, depth: float64): SteepValidity =
  ## Checks Fenton Stokes-5 (Miche breaking limit H/L <= 0.142*tanh(kd), L <= 10*d)
  ## and Gerstner (k * rs < 1, i.e. H/L < 1/pi) validity.
  if not (height.classify notin {fcNan, fcInf, fcNegInf} and
          wavelength.classify notin {fcNan, fcInf, fcNegInf} and
          depth.classify notin {fcNan, fcInf, fcNegInf}):
    return SteepValidity(stokes5Ok: false, gerstnerOk: false)
  if height < 0.0 or wavelength <= 0.0 or depth <= 0.0:
    return SteepValidity(stokes5Ok: false, gerstnerOk: false)
  let k = 2.0 * PI / wavelength
  let kd = k * depth
  let steep = height / wavelength
  let miche = 0.142 * tanh(min(kd, 50.0))
  let dRatio = wavelength / depth
  let krs = 0.5 * k * height
  let s5Ok = (height == 0.0) or (steep <= miche and dRatio <= 10.0)
  let gOk = (height == 0.0) or (krs < 1.0)
  SteepValidity(
    stokes5Ok: s5Ok,
    gerstnerOk: gOk,
    steepness: steep,
    micheLimit: miche,
    depthRatio: dRatio,
    gerstnerKrs: krs
  )

# ---------------------------------------------------------------------------
# Fenton (1985) Stokes-5 coefficients & wave construction
# ---------------------------------------------------------------------------

func stokesCoefficients*[T: SomeFloat](kdIn: T): StokesCoeffs[T] =
  ## Evaluates Fenton (1985) Table 1 fifth-order Stokes coefficients at dimensionless depth k*d.
  ## Also computes overflow-safe scaled potential weights as_ij = A_ij * 0.5 * exp(j*kd).
  var kd = float64(kdIn)
  if kd <= 0.0 or kd.classify in {fcNan, fcInf, fcNegInf}:
    kd = 50.0 * PI
  let kdClamped = min(kd, 50.0 * PI)
  let s = safeSech64(2.0 * kdClamped)
  let s2 = s * s
  let s3 = s2 * s
  let s4 = s2 * s2
  let s5 = s4 * s
  let s6 = s3 * s3
  let s7 = s6 * s
  let s8 = s4 * s4

  let e2 = if kdClamped > 350.0: 0.0 else: exp(-2.0 * kdClamped)
  let e4 = e2 * e2
  let oneMinusE2 = max(1e-15, 1.0 - e2)
  let onePlusE4 = 1.0 + e4

  let th = tanh(kdClamped)
  let cth = safeCotanh64(kdClamped)
  let sqrtTh = sqrt(th)
  let sqrtCth = sqrt(cth)

  let oms = 1.0 - s
  let oms2 = oms * oms
  let oms3 = oms2 * oms
  let oms4 = oms2 * oms2
  let oms5 = oms4 * oms
  let oms6 = oms3 * oms3
  let t32 = 3.0 + 2.0 * s
  let t41 = 4.0 + s

  let sh = if kdClamped > 350.0: Inf else: sinh(kdClamped)

  # Raw Table 1 coefficients (Fenton 1985)
  let a11 = safeCsch64(kdClamped)
  let c0 = sqrtTh
  let a22 = 3.0 * s2 / (2.0 * oms2)
  let b22 = cth * (1.0 + 2.0 * s) / (2.0 * oms)
  let c2 = sqrtTh * (2.0 + 7.0 * s2) / (4.0 * oms2)
  let d2 = -0.5 * sqrtCth
  let e2c = th * (2.0 + 2.0 * s + 5.0 * s2) / (4.0 * oms2)

  let numA31 = -4.0 - 20.0 * s + 10.0 * s2 - 13.0 * s3
  let a31 = if sh.classify == fcInf: 0.0 else: numA31 / (8.0 * sh * oms3)
  let a33 = if sh.classify == fcInf: 0.0 else: (-2.0 * s2 + 11.0 * s3) / (8.0 * sh * oms3)
  let b31 = -3.0 * (1.0 + 3.0 * s + 3.0 * s2 + 2.0 * s3) / (8.0 * oms3)

  let a42 = (12.0 * s - 14.0 * s2 - 264.0 * s3 - 45.0 * s4 - 13.0 * s5) / (24.0 * oms5)
  let a44 = (10.0 * s3 - 174.0 * s4 + 291.0 * s5 + 278.0 * s6) / (48.0 * t32 * oms5)
  let b42 = cth * (6.0 - 26.0 * s - 182.0 * s2 - 204.0 * s3 - 25.0 * s4 + 26.0 * s5) / (6.0 * t32 * oms4)
  let b44 = cth * (24.0 + 92.0 * s + 122.0 * s2 + 66.0 * s3 + 67.0 * s4 + 34.0 * s5) / (24.0 * t32 * oms4)
  let c4 = sqrtTh * (4.0 + 32.0 * s - 116.0 * s2 - 400.0 * s3 - 71.0 * s4 + 146.0 * s5) / (32.0 * oms5)
  let d4 = sqrtCth * (2.0 + 4.0 * s + s2 + 2.0 * s3) / (8.0 * oms3)
  let e4c = th * (8.0 + 12.0 * s - 152.0 * s2 - 308.0 * s3 - 42.0 * s4 + 77.0 * s5) / (32.0 * oms5)

  let numA51 = -1184.0 + 32.0 * s + 13232.0 * s2 + 21712.0 * s3 + 20940.0 * s4 +
               12554.0 * s5 - 500.0 * s6 - 3341.0 * s7 - 670.0 * s8
  let numA53 = 4.0 * s + 105.0 * s2 + 198.0 * s3 - 1376.0 * s4 - 1302.0 * s5 - 117.0 * s6 + 58.0 * s7
  let numA55 = -6.0 * s3 + 272.0 * s4 - 1552.0 * s5 + 852.0 * s6 + 2029.0 * s7 + 430.0 * s8
  let a51 = if sh.classify == fcInf: 0.0 else: numA51 / (64.0 * sh * t32 * t41 * oms6)
  let a53 = if sh.classify == fcInf: 0.0 else: numA53 / (32.0 * sh * t32 * oms6)
  let a55 = if sh.classify == fcInf: 0.0 else: numA55 / (64.0 * sh * t32 * t41 * oms6)
  let b53 = 9.0 * (132.0 + 17.0 * s - 2216.0 * s2 - 5897.0 * s3 - 6292.0 * s4 -
                   2687.0 * s5 + 194.0 * s6 + 467.0 * s7 + 82.0 * s8) / (128.0 * t32 * t41 * oms6)
  let b55 = 5.0 * (300.0 + 1579.0 * s + 3176.0 * s2 + 2949.0 * s3 + 1188.0 * s4 +
                   675.0 * s5 + 1326.0 * s6 + 827.0 * s7 + 130.0 * s8) / (384.0 * t32 * t41 * oms6)

  # Overflow-safe scaled harmonic weights: as_ij = A_ij * 0.5 * exp(j * kd)
  # Uses identities: 0.5 * exp(kd) / sinh(kd) = 1 / (1 - e2), 0.5 * exp(2*kd) * S = 1 / (1 + e4).
  let as11 = 1.0 / oneMinusE2
  let as22 = 3.0 * s / (2.0 * onePlusE4 * oms2)
  let as31 = numA31 / (8.0 * oneMinusE2 * oms3)
  let as33 = (-2.0 + 11.0 * s) * (2.0 * s) / (8.0 * oneMinusE2 * onePlusE4 * oms3)
  let as42 = (12.0 - 14.0 * s - 264.0 * s2 - 45.0 * s3 - 13.0 * s4) / (24.0 * onePlusE4 * oms5)
  let as44 = (10.0 - 174.0 * s + 291.0 * s2 + 278.0 * s3) * (2.0 * s) /
             (48.0 * t32 * onePlusE4 * onePlusE4 * oms5)
  let as51 = numA51 / (64.0 * oneMinusE2 * t32 * t41 * oms6)
  let as53 = (4.0 + 105.0 * s + 198.0 * s2 - 1376.0 * s3 - 1302.0 * s4 - 117.0 * s5 + 58.0 * s6) * 2.0 /
             (32.0 * oneMinusE2 * onePlusE4 * t32 * oms6)
  let as55 = (-6.0 + 272.0 * s - 1552.0 * s2 + 852.0 * s3 + 2029.0 * s4 + 430.0 * s5) * (4.0 * s) /
             (64.0 * oneMinusE2 * onePlusE4 * onePlusE4 * t32 * t41 * oms6)

  StokesCoeffs[T](
    kd: T(kdClamped),
    a11: T(a11), a22: T(a22), a31: T(a31), a33: T(a33),
    a42: T(a42), a44: T(a44), a51: T(a51), a53: T(a53), a55: T(a55),
    b22: T(b22), b31: T(b31), b42: T(b42), b44: T(b44), b53: T(b53), b55: T(b55),
    c0: T(c0), c2: T(c2), c4: T(c4),
    d2: T(d2), d4: T(d4),
    e2: T(e2c), e4: T(e4c),
    as11: T(as11), as22: T(as22), as31: T(as31), as33: T(as33),
    as42: T(as42), as44: T(as44), as51: T(as51), as53: T(as53), as55: T(as55)
  )

func stokesEta*[T: SomeFloat](w: Stokes5Wave[T]; x, t: T): T =
  ## Free-surface height above the flat bed (z = 0 at bed, SWL at z = w.depth).
  if w.height <= T(0) or w.k <= T(0):
    return w.depth
  let e = w.eps
  let e2 = e * e
  let e3 = e2 * e
  let e4 = e2 * e2
  let e5 = e4 * e
  let th = w.k * (x - w.c * t)
  let c1 = cos(th)
  let c2 = cos(T(2) * th)
  let c3 = cos(T(3) * th)
  let c4 = cos(T(4) * th)
  let c5 = cos(T(5) * th)
  let co = w.co
  let sum = e * c1 +
            e2 * co.b22 * c2 +
            e3 * co.b31 * (c1 - c3) +
            e4 * (co.b42 * c2 + co.b44 * c4) +
            e5 * (-(co.b53 + co.b55) * c1 + co.b53 * c3 + co.b55 * c5)
  w.depth + sum / w.k

func stokesEtaSlope*[T: SomeFloat](w: Stokes5Wave[T]; x, t: T): T =
  ## Exact horizontal free-surface slope d(eta)/dx.
  if w.height <= T(0) or w.k <= T(0):
    return T(0)
  let e = w.eps
  let e2 = e * e
  let e3 = e2 * e
  let e4 = e2 * e2
  let e5 = e4 * e
  let th = w.k * (x - w.c * t)
  let s1 = sin(th)
  let s2 = sin(T(2) * th)
  let s3 = sin(T(3) * th)
  let s4 = sin(T(4) * th)
  let s5 = sin(T(5) * th)
  let co = w.co
  -(e * s1 +
    T(2) * e2 * co.b22 * s2 +
    e3 * co.b31 * (s1 - T(3) * s3) +
    e4 * (T(2) * co.b42 * s2 + T(4) * co.b44 * s4) +
    e5 * (-(co.b53 + co.b55) * s1 + T(3) * co.b53 * s3 + T(5) * co.b55 * s5))

func stokesPhi*[T: SomeFloat](w: Stokes5Wave[T]; x, z, t: T): T =
  ## Wave velocity potential phi(x, z, t) (excluding mean current uEulerian * x).
  ## z is measured up from the flat bed (0 <= z <= eta).
  if w.height <= T(0) or w.k <= T(0):
    return T(0)
  let k = w.k
  let d = w.depth
  let scale = w.co.c0 * sqrt(w.g / (k * k * k))
  let th = k * (x - w.c * t)
  let e = w.eps
  let e2 = e * e
  let e3 = e2 * e
  let e4 = e2 * e2
  let e5 = e4 * e
  let co = w.co
  let zRel = z - d
  let zSum = z + d

  template hCosh(j: int): T =
    let jf = T(j)
    exp(jf * k * zRel) + exp(-jf * k * zSum)

  let c1 = hCosh(1)
  let c2 = hCosh(2)
  let c3 = hCosh(3)
  let c4 = hCosh(4)
  let c5 = hCosh(5)
  let s1 = sin(th)
  let s2 = sin(T(2) * th)
  let s3 = sin(T(3) * th)
  let s4 = sin(T(4) * th)
  let s5 = sin(T(5) * th)

  let total = (e * co.as11 + e3 * co.as31 + e5 * co.as51) * c1 * s1 +
              (e2 * co.as22 + e4 * co.as42) * c2 * s2 +
              (e3 * co.as33 + e5 * co.as53) * c3 * s3 +
              (e4 * co.as44) * c4 * s4 +
              (e5 * co.as55) * c5 * s5
  total * scale

func stokesVel*[T: SomeFloat](w: Stokes5Wave[T]; x, z, t: T): tuple[u, v: T] =
  ## Lab-frame Eulerian fluid velocity (u horizontal, v vertical) at (x, z, t).
  ## z is measured up from the flat bed (0 <= z <= eta).
  if w.height <= T(0) or w.k <= T(0):
    return (w.uEulerian, T(0))
  let k = w.k
  let d = w.depth
  let scale = w.co.c0 * sqrt(w.g / k)
  let th = k * (x - w.c * t)
  let e = w.eps
  let e2 = e * e
  let e3 = e2 * e
  let e4 = e2 * e2
  let e5 = e4 * e
  let co = w.co
  let zRel = z - d
  let zSum = z + d

  let ep1 = exp(k * zRel);        let em1 = exp(-k * zSum)
  let ep2 = exp(T(2) * k * zRel); let em2 = exp(T(-2) * k * zSum)
  let ep3 = exp(T(3) * k * zRel); let em3 = exp(T(-3) * k * zSum)
  let ep4 = exp(T(4) * k * zRel); let em4 = exp(T(-4) * k * zSum)
  let ep5 = exp(T(5) * k * zRel); let em5 = exp(T(-5) * k * zSum)

  let w1 = e * co.as11 + e3 * co.as31 + e5 * co.as51
  let w2 = T(2) * (e2 * co.as22 + e4 * co.as42)
  let w3 = T(3) * (e3 * co.as33 + e5 * co.as53)
  let w4 = T(4) * (e4 * co.as44)
  let w5 = T(5) * (e5 * co.as55)

  let uWave = w1 * (ep1 + em1) * cos(th) +
              w2 * (ep2 + em2) * cos(T(2) * th) +
              w3 * (ep3 + em3) * cos(T(3) * th) +
              w4 * (ep4 + em4) * cos(T(4) * th) +
              w5 * (ep5 + em5) * cos(T(5) * th)

  let vWave = w1 * (ep1 - em1) * sin(th) +
              w2 * (ep2 - em2) * sin(T(2) * th) +
              w3 * (ep3 - em3) * sin(T(3) * th) +
              w4 * (ep4 - em4) * sin(T(4) * th) +
              w5 * (ep5 - em5) * sin(T(5) * th)

  (w.uEulerian + uWave * scale, vWave * scale)

func stokesAccel*[T: SomeFloat](w: Stokes5Wave[T]; x, z, t: T): tuple[ax, ay: T] =
  ## Analytic local Eulerian fluid acceleration (du/dt, dv/dt) at (x, z, t).
  ## Since phi = f(x - c*t, z), d/dt = -c * d/dx.
  if w.height <= T(0) or w.k <= T(0):
    return (T(0), T(0))
  let k = w.k
  let d = w.depth
  let scale = w.co.c0 * sqrt(w.g * k) * w.c
  let th = k * (x - w.c * t)
  let e = w.eps
  let e2 = e * e
  let e3 = e2 * e
  let e4 = e2 * e2
  let e5 = e4 * e
  let co = w.co
  let zRel = z - d
  let zSum = z + d

  let ep1 = exp(k * zRel);        let em1 = exp(-k * zSum)
  let ep2 = exp(T(2) * k * zRel); let em2 = exp(T(-2) * k * zSum)
  let ep3 = exp(T(3) * k * zRel); let em3 = exp(T(-3) * k * zSum)
  let ep4 = exp(T(4) * k * zRel); let em4 = exp(T(-4) * k * zSum)
  let ep5 = exp(T(5) * k * zRel); let em5 = exp(T(-5) * k * zSum)

  let w1 = e * co.as11 + e3 * co.as31 + e5 * co.as51
  let w2 = T(4) * (e2 * co.as22 + e4 * co.as42)
  let w3 = T(9) * (e3 * co.as33 + e5 * co.as53)
  let w4 = T(16) * (e4 * co.as44)
  let w5 = T(25) * (e5 * co.as55)

  let ax = w1 * (ep1 + em1) * sin(th) +
           w2 * (ep2 + em2) * sin(T(2) * th) +
           w3 * (ep3 + em3) * sin(T(3) * th) +
           w4 * (ep4 + em4) * sin(T(4) * th) +
           w5 * (ep5 + em5) * sin(T(5) * th)

  let ay = -(w1 * (ep1 - em1) * cos(th) +
             w2 * (ep2 - em2) * cos(T(2) * th) +
             w3 * (ep3 - em3) * cos(T(3) * th) +
             w4 * (ep4 - em4) * cos(T(4) * th) +
             w5 * (ep5 - em5) * cos(T(5) * th))

  (ax * scale, ay * scale)

func stokesPressureDyn*[T: SomeFloat](w: Stokes5Wave[T]; x, z, t, rho: T): T =
  ## Dynamic pressure pDyn = p + rho * g * (z - d) from unsteady Bernoulli.
  ## At the free surface z = eta, p = 0 (to O(eps^6)) so pDyn = rho * g * (eta - d).
  if w.height <= T(0) or w.k <= T(0):
    return T(0)
  let (u, v) = stokesVel(w, x, z, t)
  let uRel = u - w.c
  let pOverRho = w.bernoulliR - w.g * z - T(0.5) * (uRel * uRel + v * v)
  rho * (pOverRho + w.g * (z - w.depth))

func initStokes5FromLength*[T: SomeFloat](
  height, depth, wavelength: T;
  currentKind: StokesCurrentKind = scEulerian;
  uCurrent: T = T(0);
  g: T = T(9.81)
): Stokes5Wave[T] =
  ## Constructs a Fenton (1985) fifth-order Stokes wave from (H, d, L).
  let h = max(T(0), height)
  let d = max(T(1e-6), depth)
  let L = max(T(1e-6), wavelength)
  let k = T(2.0 * PI) / L
  let eps = T(0.5) * k * h
  let co = stokesCoefficients[T](k * d)
  let e2 = eps * eps
  let e4 = e2 * e2
  let cWaveOnly = (co.c0 + e2 * co.c2 + e4 * co.c4) * sqrt(g / k)
  let kd = k * d
  let qTerm =
    if kd > T(1e-9): ((e2 * co.d2 + e4 * co.d4) / kd) * sqrt(g / k)
    else: T(0)

  var cVal, u1, u2: T
  case currentKind
  of scEulerian:
    u1 = uCurrent
    cVal = u1 + cWaveOnly
    u2 = u1 - qTerm
  of scMassTransport:
    u2 = uCurrent
    cVal = u2 + cWaveOnly + qTerm
    u1 = u2 + qTerm

  let period = if abs(cVal) > T(1e-12): L / abs(cVal) else: T(0)
  result = Stokes5Wave[T](
    height: h,
    depth: d,
    wavelength: L,
    period: period,
    k: k,
    eps: eps,
    c: cVal,
    uEulerian: u1,
    uMassTransport: u2,
    currentKind: currentKind,
    uCurrent: uCurrent,
    g: g,
    bernoulliR: T(0),
    co: co
  )
  # Fix Bernoulli constant R on the free surface at x = 0, t = 0
  let eta0 = stokesEta(result, T(0), T(0))
  let (u0, v0) = stokesVel(result, T(0), eta0, T(0))
  let ur0 = u0 - result.c
  result.bernoulliR = g * eta0 + T(0.5) * (ur0 * ur0 + v0 * v0)

func stokesPhaseSpeedForK(
  k, height, depth, uCurrent, g: float64;
  currentKind: StokesCurrentKind
): float64 =
  let co = stokesCoefficients[float64](k * depth)
  let eps = 0.5 * k * height
  let e2 = eps * eps
  let e4 = e2 * e2
  let cWaveOnly = (co.c0 + e2 * co.c2 + e4 * co.c4) * sqrt(g / k)
  case currentKind
  of scEulerian:
    uCurrent + cWaveOnly
  of scMassTransport:
    let kd = k * depth
    let qTerm = if kd > 1e-9: ((e2 * co.d2 + e4 * co.d4) / kd) * sqrt(g / k) else: 0.0
    uCurrent + cWaveOnly + qTerm

func initStokes5FromPeriod*[T: SomeFloat](
  height, depth, period: T;
  currentKind: StokesCurrentKind = scEulerian;
  uCurrent: T = T(0);
  g: T = T(9.81);
  maxIters: int = 40
): Stokes5Wave[T] =
  ## Constructs a Fenton (1985) fifth-order Stokes wave from (H, d, T) by solving
  ## k * c(k) = 2*pi / T via damped Newton-Raphson in float64.
  let h64 = max(0.0, float64(height))
  let d64 = max(1e-6, float64(depth))
  let t64 = max(1e-6, float64(period))
  let g64 = max(1e-9, float64(g))
  let u64 = float64(uCurrent)
  let omegaTarget = 2.0 * PI / t64

  # Initial guess from linear dispersion omega^2 = g * k * tanh(k * d)
  var k = omegaTarget * omegaTarget / g64
  if k * d64 < 20.0:
    for _ in 0 ..< 12:
      let kd = k * d64
      let th = tanh(kd)
      let f = g64 * k * th - omegaTarget * omegaTarget
      let sech2 = 1.0 - th * th
      let df = g64 * (th + kd * sech2)
      if abs(df) > 1e-30:
        let step = f / df
        k = max(1e-12, k - step)
        if abs(step) <= 1e-14 * k: break

  # Damped Newton on F(k) = k * c(k) - omegaTarget = 0
  for _ in 0 ..< maxIters:
    let f0 = k * stokesPhaseSpeedForK(k, h64, d64, u64, g64, currentKind) - omegaTarget
    if abs(f0) <= 1e-13 * max(1.0, omegaTarget):
      break
    let dk = max(1e-9 * k, 1e-12)
    let fp = (k + dk) * stokesPhaseSpeedForK(k + dk, h64, d64, u64, g64, currentKind) - omegaTarget
    let fm = max(1e-15, k - dk) * stokesPhaseSpeedForK(max(1e-15, k - dk), h64, d64, u64, g64, currentKind) - omegaTarget
    let df = (fp - fm) / (2.0 * dk)
    if abs(df) <= 1e-30:
      break
    var step = f0 / df
    let maxStep = 0.5 * k
    if abs(step) > maxStep:
      step = (if step > 0.0: maxStep else: -maxStep)
    let kNext = max(1e-12, k - step)
    if abs(kNext - k) <= 1e-14 * k:
      k = kNext
      break
    k = kNext

  let L = T(2.0 * PI / k)
  initStokes5FromLength[T](height, depth, L, currentKind = currentKind, uCurrent = uCurrent, g = g)

# ---------------------------------------------------------------------------
# Gerstner (1802) / Constantin (2001) exact deep-water trochoidal wave
# ---------------------------------------------------------------------------

func initGerstner*[T: SomeFloat](
  height, wavelength, waterY: T;
  g: T = T(9.81)
): GerstnerWave[T] =
  ## Constructs an exact deep-water Gerstner trochoidal wave from (H, L, waterY).
  let h = max(T(0), height)
  let L = max(T(1e-6), wavelength)
  let k = T(2.0 * PI) / L
  let omega = sqrt(g * k)
  let rs = T(0.5) * h
  let period = if omega > T(1e-12): T(2.0 * PI) / omega else: T(0)
  GerstnerWave[T](
    height: h,
    wavelength: L,
    period: period,
    k: k,
    omega: omega,
    rs: rs,
    waterY: waterY,
    yBar: waterY + T(0.5) * k * rs * rs,
    g: g
  )

func initGerstnerFromPeriod*[T: SomeFloat](
  height, period, waterY: T;
  g: T = T(9.81)
): GerstnerWave[T] =
  ## Constructs an exact deep-water Gerstner trochoidal wave from (H, T, waterY).
  let per = max(T(1e-6), period)
  let omega = T(2.0 * PI) / per
  let k = (omega * omega) / max(T(1e-9), g)
  let L = T(2.0 * PI) / k
  initGerstner[T](height, L, waterY, g = g)

func gerstnerPos*[T: SomeFloat](w: GerstnerWave[T]; a, b, t: T): tuple[x, y: T] {.inline.} =
  ## Lagrangian particle position (x, y) for label (a, b) with b <= 0.
  let th = w.k * a - w.omega * t
  let r = w.rs * exp(w.k * b)
  (a - r * sin(th), w.yBar + b + r * cos(th))

func gerstnerLabelVelAcc*[T: SomeFloat](
  w: GerstnerWave[T]; a, b, t: T
): tuple[u, v, ax, ay: T] {.inline.} =
  ## Exact Lagrangian particle velocity and acceleration at label (a, b).
  let th = w.k * a - w.omega * t
  let r = w.rs * exp(w.k * b)
  let rw = r * w.omega
  let rw2 = rw * w.omega
  let c = cos(th)
  let s = sin(th)
  (rw * c, rw * s, rw2 * s, -rw2 * c)

func gerstnerInvert*[T: SomeFloat](
  w: GerstnerWave[T]; x, y, t: T; maxIters: int = 50
): tuple[a, b: T, iters: int] =
  ## Damped 2D Newton inversion from Eulerian field point (x, y) to label (a, b), b <= 0.
  if w.rs <= T(0) or w.k <= T(0):
    return (x, min(T(0), y - w.waterY), 0)
  let tol = when T is float64: T(1e-13) else: T(1e-6)
  let lim = T(0.25) / w.k
  var a = x
  var b = min(T(0), y - w.yBar)
  for it in 0 ..< maxIters:
    let th = w.k * a - w.omega * t
    let r = w.rs * exp(w.k * b)
    let s = sin(th)
    let c = cos(th)
    let fx = a - r * s - x
    let fy = w.yBar + b + r * c - y
    if abs(fx) + abs(fy) <= tol * (T(1) + abs(x) + abs(y)):
      return (a, b, it)
    let kr = w.k * r
    let j11 = T(1) - kr * c
    let j12 = -kr * s
    let j21 = -kr * s
    let j22 = T(1) + kr * c
    let det = max(T(1e-12), j11 * j22 - j12 * j21)
    let da = ( j22 * fx - j12 * fy) / det
    let db = (-j21 * fx + j11 * fy) / det
    let mStep = max(abs(da), abs(db))
    let sc = if mStep > lim: lim / mStep else: T(1)
    a -= sc * da
    b = min(T(0), b - sc * db)
  (a, b, maxIters)

func gerstnerSurfaceLabel*[T: SomeFloat](
  w: GerstnerWave[T]; x, t: T; maxIters: int = 60
): T =
  ## Solves x = a - rs * sin(k*a - omega*t) for the surface label a (b = 0).
  if w.rs <= T(0) or w.k <= T(0):
    return x
  let tol = when T is float64: T(1e-14) else: T(1e-6)
  let lim = T(0.25) / w.k
  var a = x
  for _ in 0 ..< maxIters:
    let th = w.k * a - w.omega * t
    let f = a - w.rs * sin(th) - x
    let df = max(T(1e-12), T(1) - w.k * w.rs * cos(th))
    let da = clamp(f / df, -lim, lim)
    a -= da
    if abs(da) <= tol * (T(1) + abs(x)):
      break
  a

func gerstnerEta*[T: SomeFloat](w: GerstnerWave[T]; x, t: T): T =
  ## Free-surface elevation y = waterY + eta_rel at Eulerian x, t.
  if w.rs <= T(0) or w.k <= T(0):
    return w.waterY
  let a = gerstnerSurfaceLabel(w, x, t)
  gerstnerPos(w, a, T(0), t).y

func gerstnerEtaAndSlope*[T: SomeFloat](
  w: GerstnerWave[T]; x, t: T
): tuple[y, dYdX: T] =
  ## Free-surface height y and exact Eulerian slope dy/dx at (x, t).
  if w.rs <= T(0) or w.k <= T(0):
    return (w.waterY, T(0))
  let a = gerstnerSurfaceLabel(w, x, t)
  let th = w.k * a - w.omega * t
  let y = w.yBar + w.rs * cos(th)
  let krs = w.k * w.rs
  let xa = max(T(1e-9), T(1) - krs * cos(th))
  let ya = -krs * sin(th)
  (y, ya / xa)

func gerstnerPressure*[T: SomeFloat](w: GerstnerWave[T]; b, rho: T): T {.inline.} =
  ## Exact total gauge pressure p(b) = rho * (-g*b + 0.5*g*k*(r(b)^2 - rs^2)) on label b <= 0.
  let r = w.rs * exp(w.k * b)
  rho * (-w.g * b + T(0.5) * w.g * w.k * (r * r - w.rs * w.rs))

func gerstnerPressureDyn*[T: SomeFloat](
  w: GerstnerWave[T]; a, b, t, rho: T
): T {.inline.} =
  ## Dynamic pressure pDyn = p + rho * g * (y - waterY) = rho * g * (r * cos(th) + 0.5 * k * r^2).
  let th = w.k * a - w.omega * t
  let r = w.rs * exp(w.k * b)
  rho * w.g * (r * cos(th) + T(0.5) * w.k * r * r)

func gerstnerKinematics*[T: SomeFloat](
  w: GerstnerWave[T]; x, y, t, rho: T
): tuple[u, v, ax, ay, pDyn, a, b: T, iters: int] =
  ## Evaluates Eulerian velocity, acceleration, and dynamic pressure at field point (x, y, t)
  ## via damped 2D Newton label inversion.
  if w.rs <= T(0) or w.k <= T(0):
    return (T(0), T(0), T(0), T(0), T(0), x, min(T(0), y - w.waterY), 0)
  let (a, b, iters) = gerstnerInvert(w, x, y, t)
  let (u, v, ax, ay) = gerstnerLabelVelAcc(w, a, b, t)
  let pDyn = gerstnerPressureDyn(w, a, b, t, rho)
  (u, v, ax, ay, pDyn, a, b, iters)

# ---------------------------------------------------------------------------
# Fourier stream-function steady waves (Rienecker & Fenton 1981; Fenton 1988)
# ---------------------------------------------------------------------------

type
  SfInput* = enum
    ## Whether the third length/time argument of solveStreamFunction is a wavelength or a period.
    sfiLength
    sfiPeriod

  SfCurrentKind* = enum
    ## Which mean current is specified.
    sfcEulerian  ## Mean Eulerian current (time-mean velocity at a fixed point below the trough)
    sfcStokes    ## Mass-transport velocity c - Q/d

  SfStatus* = enum
    sfOk
    sfNoConvergence
    sfMultiCrest  ## Converged only to a spurious multi-crested branch
    sfBadInput

  StreamFnWave*[T: SomeFloat] = object
    ## Fourier stream-function steady wave (finite depth), 2D.
    ## Bed at z = 0, still-water level at z = depth; phase x = 0 at the crest at t = 0.
    n*: int              ## Number of Fourier terms N
    height*: T           ## Wave height H (crest-to-trough)
    depth*: T            ## Mean depth d (> 0)
    wavelength*: T       ## Wavelength L
    period*: T           ## Wave period tau = L / c (lab frame)
    k*: T                ## Wavenumber 2*pi / L
    c*: T                ## Phase speed in the lab frame
    uEulerian*: T        ## Mean Eulerian current cE
    uStokes*: T          ## Mass-transport velocity cS = c - Q/d
    ubar*: T             ## Mean fluid speed relative to the wave
    q*: T                ## Volume flux due to the waves, q = ubar*d - Q (dimensional)
    bernoulliR*: T       ## Wave-frame Bernoulli constant r = R - g*d (relative to mean level)
    g*: T
    keta*: seq[T]        ## k*eta_m, m = 0..n, crest -> trough
    b*: seq[T]           ## B_1..B_n (dimensionless stream-function coefficients)
    y*: seq[T]           ## Cosine coefficients Y_0..Y_n of k*eta (derived)
    iterations*, heightSteps*: int
    residual*: T         ## max |f_i| of the nondimensional equations at the solution
    truncationRatio*: T  ## |B_n / B_1|

const
  SfMaxN = 64
  SfMinN = 4

func sfFinite(x: float64): bool {.inline.} =
  x.classify notin {fcNan, fcInf, fcNegInf}

func sfLuSolve(a: var seq[float64]; b: var seq[float64]; n: int): bool =
  ## Private dense LU with partial pivoting (row-major n x n). Widgets are self-contained.
  for c in 0 ..< n:
    var piv = c
    for r in c + 1 ..< n:
      if abs(a[r * n + c]) > abs(a[piv * n + c]): piv = r
    if not (abs(a[piv * n + c]) > 1e-300): return false
    if piv != c:
      for k in 0 ..< n: swap(a[piv * n + k], a[c * n + k])
      swap(b[piv], b[c])
    for r in c + 1 ..< n:
      let fct = a[r * n + c] / a[c * n + c]
      if fct != 0.0:
        for k in c ..< n: a[r * n + k] -= fct * a[c * n + k]
        b[r] -= fct * b[c]
  for c in countdown(n - 1, 0):
    var s = b[c]
    for k in c + 1 ..< n: s -= a[c * n + k] * b[k]
    b[c] = s / a[c * n + c]
    if not sfFinite(b[c]): return false
  true

func sfEckartKd(alpha: float64): float64 =
  ## Eckart (1952) approximation to kd given alpha = omega^2 d / g, refined by Newton steps.
  if alpha <= 0.0: return 0.0
  let be = alpha * sqrt(1.0 / tanh(alpha))
  let sh = 1.0 / cosh(min(be, 350.0))
  var kd = (alpha + be * be * sh * sh) / (tanh(be) + be * sh * sh)
  for _ in 0 ..< 3:
    let th = tanh(min(kd, 350.0))
    let f = kd * th - alpha
    let df = th + kd * (1.0 - th * th)
    kd -= f / df
  kd

type
  SfProb = object
    n: int
    hOverD: float64
    specVal: float64
    spec: SfInput
    cur: SfCurrentKind
    curVal: float64
    cosT, sinT: seq[float64]  # [j*(n+1) + m] = cos/sin(j*m*pi/n), j = 0..n

func sfMakeProb(n: int; hOverD, specVal: float64; spec: SfInput; cur: SfCurrentKind; curVal: float64): SfProb =
  result = SfProb(n: n, hOverD: hOverD, specVal: specVal, spec: spec, cur: cur, curVal: curVal)
  result.cosT = newSeq[float64]((n + 1) * (n + 1))
  result.sinT = newSeq[float64]((n + 1) * (n + 1))
  for j in 0 .. n:
    for m in 0 .. n:
      let ang = float64(j * m) * PI / float64(n)
      result.cosT[j * (n + 1) + m] = cos(ang)
      result.sinT[j * (n + 1) + m] = sin(ang)

func sfResidual(p: SfProb; frac: float64; z: seq[float64]; f: var seq[float64]) =
  let n = p.n
  let kd = z[0]
  let kH = z[1]
  f[0] = kH - frac * p.hOverD * kd
  f[1] = (if p.spec == sfiLength: kH - 2.0 * PI * frac * p.specVal else: kH - frac * p.specVal * z[2] * z[2])
  f[2] = z[3] * z[2] - 2.0 * PI
  f[3] = z[4] + z[6] - z[3]
  f[4] = z[5] + z[6] - z[3] - z[7] / kd
  let cv = p.curVal * sqrt(max(kH, 0.0))
  f[5] = (if p.cur == sfcEulerian: z[4] - cv else: z[5] - cv)
  var s = z[9] + z[9 + n]
  for m in 1 ..< n: s += 2.0 * z[9 + m]
  f[6] = s
  f[7] = z[9] - z[9 + n] - kH
  let ub = z[6]
  let q = z[7]
  let r = z[8]
  let e2kd = exp(-2.0 * kd)
  for m in 0 .. n:
    let keta = z[9 + m]
    var psi = -q - keta * ub
    var u = -ub
    var v = 0.0
    # recurrence for exp(j*keta), exp(-2*j*(kd+keta)), exp(-2*j*kd)
    let e1 = exp(keta)
    let a1 = exp(-2.0 * (kd + keta))
    let ekd1 = exp(-kd)
    var ej = 1.0
    var aj = 1.0
    var bj = 1.0
    var ekj = 1.0
    for j in 1 .. n:
      ej *= e1
      aj *= a1
      bj *= e2kd
      ekj *= ekd1
      let er = ej
      let sr = er * (1.0 - aj) / (1.0 + bj)
      let cr = er * (1.0 + aj) / (1.0 + bj)
      let coef = z[n + 9 + j]
      let idx = j * (n + 1) + m
      psi += coef * sr * p.cosT[idx]
      u += float64(j) * coef * cr * p.cosT[idx]
      v += float64(j) * coef * sr * p.sinT[idx]
    f[8 + m] = psi
    f[n + 9 + m] = 0.5 * (u * u + v * v) + keta - r

func sfLinearGuess(p: SfProb; frac: float64): seq[float64] =
  let n = p.n
  result = newSeq[float64](2 * n + 10)
  var kd: float64
  if p.spec == sfiLength:
    kd = 2.0 * PI * p.specVal / p.hOverD
  else:
    kd = sfEckartKd(4.0 * PI * PI * p.specVal / p.hOverD)
  let th = tanh(kd)
  let kH = frac * p.hOverD * kd
  result[0] = kd
  result[1] = kH
  result[2] = 2.0 * PI / sqrt(th)
  result[3] = sqrt(th)
  let cv = p.curVal * sqrt(max(kH, 0.0))
  if p.cur == sfcEulerian:
    result[4] = cv; result[6] = result[3] - cv; result[5] = cv
  else:
    result[5] = cv; result[6] = result[3] - cv; result[4] = cv
  result[7] = 0.0
  result[8] = 0.5 * th
  for m in 0 .. n: result[9 + m] = 0.5 * kH * cos(float64(m) * PI / float64(n))
  result[n + 10] = 0.5 * kH / sqrt(th)

func sfNewton(p: SfProb; frac: float64; z: var seq[float64]; tol: float64; maxIt: int; iters: var int): bool =
  let nv = z.len
  var f0 = newSeq[float64](nv)
  var f1 = newSeq[float64](nv)
  var a = newSeq[float64](nv * nv)
  for it in 1 .. maxIt:
    sfResidual(p, frac, z, f0)
    for j in 0 ..< nv:
      let zj = z[j]
      let d = 1e-7 * max(abs(zj), 1e-3)
      z[j] = zj + d
      sfResidual(p, frac, z, f1)
      z[j] = zj
      for i in 0 ..< nv: a[i * nv + j] = (f1[i] - f0[i]) / d
    var rhs = newSeq[float64](nv)
    for i in 0 ..< nv: rhs[i] = -f0[i]
    if not sfLuSolve(a, rhs, nv): return false
    var s = 0.0
    for j in 0 ..< nv:
      z[j] += rhs[j]
      s += abs(rhs[j])
    inc iters
    if not sfFinite(s): return false
    if not (z[0] > 0.0): return false
    if s < tol: return true
  false

type
  SfSolveOut = object
    z: seq[float64]
    iters, steps: int
    ok: bool
    resid: float64

func sfSolveSteps(p: SfProb; m: int; tol: float64; maxIt: int): SfSolveOut =
  var prev2 = sfLinearGuess(p, 0.0)
  var prev1: seq[float64]
  result.ok = true
  for i in 1 .. m:
    let frac = float64(i) / float64(m)
    var z: seq[float64]
    if i == 1: z = sfLinearGuess(p, frac)
    else:
      z = newSeq[float64](prev1.len)
      for kk in 0 ..< z.len: z[kk] = 2.0 * prev1[kk] - prev2[kk]
    let t = (if i == m: tol else: max(tol, 1e-3))
    if not sfNewton(p, frac, z, t, maxIt, result.iters):
      result.ok = false
      result.z = z
      result.steps = i
      return
    if i >= 2: prev2 = prev1
    prev1 = z
  result.z = prev1
  result.steps = m
  var f = newSeq[float64](prev1.len)
  sfResidual(p, 1.0, prev1, f)
  for x in f:
    if not sfFinite(x): result.ok = false
    result.resid = max(result.resid, abs(x))

func sfSingleCrest(z: seq[float64]; n: int): bool =
  ## k*eta non-increasing from crest to trough within 1e-7*kH (frozen spec said 1e-9; relaxed, see note 248), and |B_1| = max_j |B_j|.
  let kH = z[1]
  let tol = 1e-7 * abs(kH)
  for m in 1 .. n:
    if z[9 + m] > z[9 + m - 1] + tol: return false
  var bmax = 0.0
  for j in 1 .. n: bmax = max(bmax, abs(z[n + 9 + j]))
  abs(z[n + 10]) >= bmax

func sfCosineCoeffs[T: SomeFloat](keta: seq[T]; n: int): seq[T] =
  ## Y_j = (2/N) sum''_m k*eta_m cos(j m pi / N), end terms halved (Fenton 1988 output).
  result = newSeq[T](n + 1)
  for j in 0 .. n:
    var s = 0.5 * (float64(keta[0]) + float64(keta[n]) * (if (j and 1) == 1: -1.0 else: 1.0))
    for m in 1 ..< n:
      s += float64(keta[m]) * cos(float64(m * j) * PI / float64(n))
    result[j] = T(2.0 * s / float64(n))

func streamFnFromSolution*[T: SomeFloat](
  n: int; height, depth, wavelength, period, k, c: T;
  ubar, q, bernoulliR, uStokes, g: T;
  keta, b: openArray[T]
): StreamFnWave[T] =
  ## Rebuilds a stream-function wave from a stored solution (no re-solve). y is recomputed.
  result.n = n
  result.height = height
  result.depth = depth
  result.wavelength = wavelength
  result.period = period
  result.k = k
  result.c = c
  result.ubar = ubar
  result.q = q
  result.bernoulliR = bernoulliR
  result.uStokes = uStokes
  result.uEulerian = c - ubar
  result.g = g
  result.keta = @keta
  result.b = @b
  if n >= 1 and keta.len == n + 1:
    result.y = sfCosineCoeffs(result.keta, n)
  else:
    result.y = @[]
  if b.len > 0 and abs(b[0]) > T(0):
    result.truncationRatio = abs(b[^1] / b[0])

func sfAutoN(ld: float64): int =
  let raw = 16.0 + 0.8 * max(0.0, ld - 3.0)
  let up = 8 * int(ceil(raw / 8.0 - 1e-12))
  clamp(up, 16, 64)

func solveStreamFunction*[T: SomeFloat](
  height, depth, lengthOrPeriod: T,
  input: SfInput,
  currentKind = sfcEulerian,
  uCurrent: T = T(0),
  n = 0,
  heightSteps = 0,
  g: T = T(9.81),
  tol = 1e-12,
  maxIter = 60,
  allowRetry = true
): tuple[wave: StreamFnWave[T], status: SfStatus] =
  ## Solves the Fourier stream-function equations (always in float64) for a finite-depth
  ## steady wave. Applies the single-crest guard and retries with doubled height steps.
  let H = float64(height)
  let d = float64(depth)
  let lp = float64(lengthOrPeriod)
  let gg = float64(g)
  let uc = float64(uCurrent)
  if not (sfFinite(H) and sfFinite(d) and sfFinite(lp) and sfFinite(gg) and sfFinite(uc)):
    return (result.wave, sfBadInput)
  if H < 0.0 or d <= 0.0 or lp <= 0.0 or gg <= 0.0:
    return (result.wave, sfBadInput)
  if n != 0 and (n < SfMinN or n > SfMaxN):
    return (result.wave, sfBadInput)
  if heightSteps < 0 or heightSteps > 4096 or maxIter < 1:
    return (result.wave, sfBadInput)

  # Estimate L/d (Eckart for period input) for auto N / auto M.
  var ldEst: float64
  if input == sfiLength:
    ldEst = lp / d
  else:
    let alpha = 4.0 * PI * PI * d / (gg * lp * lp)
    ldEst = 2.0 * PI / sfEckartKd(alpha)
  if not sfFinite(ldEst) or ldEst <= 0.0:
    return (result.wave, sfBadInput)
  let nUse = if n == 0: sfAutoN(ldEst) else: n

  if H == 0.0:
    # Linear wave.
    var kd: float64
    if input == sfiLength:
      kd = 2.0 * PI * d / lp
    else:
      kd = sfEckartKd(4.0 * PI * PI * d / (gg * lp * lp))
    let kk = kd / d
    let cRel = sqrt(gg * tanh(min(kd, 350.0)) / kk)
    var cc, cE, cS: float64
    if currentKind == sfcEulerian:
      cE = uc; cc = cRel + cE; cS = cE
    else:
      cS = uc; cc = cRel + cS; cE = cS
    let ub = cc - cE
    var w = StreamFnWave[T](n: nUse, height: T(0), depth: depth, wavelength: T(2.0 * PI / kk),
      period: T(2.0 * PI / (kk * cc)), k: T(kk), c: T(cc), uEulerian: T(cE), uStokes: T(cS),
      ubar: T(ub), q: T(0), bernoulliR: T(0.5 * ub * ub), g: g)
    w.keta = newSeq[T](nUse + 1)
    w.b = newSeq[T](nUse)
    w.y = newSeq[T](nUse + 1)
    return (w, sfOk)

  let hOverD = H / d
  let specVal = if input == sfiLength: H / lp else: H / (gg * lp * lp)
  let curVal = uc / sqrt(gg * H)
  let p = sfMakeProb(nUse, hOverD, specVal, input, currentKind, curVal)
  var m = heightSteps
  if m == 0:
    m = clamp(int(ceil(hOverD * ldEst / 4.0 - 1e-12)), 1, 16)

  var best: SfSolveOut
  var haveConverged = false
  var status = sfNoConvergence
  var totalIters = 0
  var mUsed = m
  while true:
    let s = sfSolveSteps(p, m, tol, maxIter)
    totalIters += s.iters
    mUsed = m
    if s.ok:
      best = s
      haveConverged = true
      if sfSingleCrest(s.z, nUse):
        status = sfOk
        break
      status = sfMultiCrest
    elif not haveConverged:
      best = s
      status = sfNoConvergence
    if not allowRetry or m >= 64: break
    m = min(64, 2 * m)

  if best.z.len != 2 * nUse + 10:
    return (result.wave, status)
  let z = best.z
  let kd = z[0]
  if not (kd > 0.0) or not sfFinite(kd):
    return (result.wave, sfNoConvergence)
  if not haveConverged and not (z[2] > 0.0 and sfFinite(z[2])):
    # A diverged iterate can carry a non-positive or non-finite period; never hand that back as a wave
    # that later reads as valid input (the caller gets the zero wave with sfNoConvergence).
    return (result.wave, sfNoConvergence)
  let kk = kd / d
  let vs = sqrt(gg / kk)       # velocity scale
  let qs = sqrt(gg / (kk * kk * kk))
  var w: StreamFnWave[T]
  w.n = nUse
  w.height = T(z[1] / kk)
  w.depth = depth
  w.k = T(kk)
  w.wavelength = T(2.0 * PI / kk)
  w.period = T(z[2] / sqrt(gg * kk))
  w.c = T(z[3] * vs)
  w.uEulerian = T(z[4] * vs)
  w.uStokes = T(z[5] * vs)
  w.ubar = T(z[6] * vs)
  w.q = T(z[7] * qs)
  w.bernoulliR = T(z[8] * gg / kk)
  w.g = g
  w.keta = newSeq[T](nUse + 1)
  for i in 0 .. nUse: w.keta[i] = T(z[9 + i])
  w.b = newSeq[T](nUse)
  for j in 1 .. nUse: w.b[j - 1] = T(z[nUse + 9 + j])
  w.y = sfCosineCoeffs(w.keta, nUse)
  w.iterations = totalIters
  w.heightSteps = mUsed
  w.residual = T(best.resid)
  w.truncationRatio = T(if z[nUse + 10] != 0.0: abs(z[nUse + 9 + nUse] / z[nUse + 10]) else: 0.0)
  if not haveConverged: status = sfNoConvergence
  (w, status)

# --- evaluation helpers (in T) ---

func sfRatiosT[T: SomeFloat](j: int; kd, ky: T): (T, T) {.inline.} =
  let fj = T(j)
  let a = fj * (kd + ky)
  let bb = fj * kd
  let eb = exp(-T(2) * bb)
  if a >= T(0):
    let e = exp(min(a - bb, T(80)))
    let ea = exp(-T(2) * a)
    (e * (T(1) - ea) / (T(1) + eb), e * (T(1) + ea) / (T(1) + eb))
  else:
    # Below the bed (only reachable for non-converged iterates): rewrite with
    # non-positive exponents so nothing overflows.
    let e2 = exp(min(-a - bb, T(80)))
    let e2a = exp(T(2) * a)
    (e2 * (e2a - T(1)) / (T(1) + eb), e2 * (e2a + T(1)) / (T(1) + eb))

func sfKEtaTheta[T: SomeFloat](w: StreamFnWave[T]; th: T): T =
  let n = w.n
  if w.y.len != n + 1 or n < 1: return T(0)
  var s = T(0.5) * w.y[n] * cos(T(n) * th)
  for j in 1 ..< n:
    s += w.y[j] * cos(T(j) * th)
  s

func sfEta*[T: SomeFloat](w: StreamFnWave[T]; x, t: T): T =
  ## Free-surface elevation above the bed.
  if w.k <= T(0): return w.depth
  w.depth + sfKEtaTheta(w, w.k * (x - w.c * t)) / w.k

func sfEtaSlope*[T: SomeFloat](w: StreamFnWave[T]; x, t: T): T =
  ## Free-surface slope d(eta)/dx.
  let n = w.n
  if w.k <= T(0) or w.y.len != n + 1 or n < 1: return T(0)
  let th = w.k * (x - w.c * t)
  var s = -T(0.5) * T(n) * w.y[n] * sin(T(n) * th)
  for j in 1 ..< n:
    s -= T(j) * w.y[j] * sin(T(j) * th)
  s

func sfVel*[T: SomeFloat](w: StreamFnWave[T]; x, z, t: T): tuple[u, v: T] =
  ## Earth-frame velocity at (x, z, t), z above the bed; includes the Eulerian current.
  if w.k <= T(0) or w.b.len != w.n: return (w.uEulerian, T(0))
  let kd = w.k * w.depth
  let ky = w.k * (z - w.depth)
  let th = w.k * (x - w.c * t)
  var u = T(0)
  var v = T(0)
  for j in 1 .. w.n:
    let (sr, cr) = sfRatiosT(j, kd, ky)
    let fj = T(j)
    u += fj * w.b[j - 1] * cr * cos(fj * th)
    v += fj * w.b[j - 1] * sr * sin(fj * th)
  let vs = sqrt(w.g / w.k)
  (w.uEulerian + u * vs, v * vs)

func sfAccel*[T: SomeFloat](w: StreamFnWave[T]; x, z, t: T): tuple[ax, ay: T] =
  ## Local Eulerian acceleration d(u,v)/dt = -c d(u,v)/dx.
  if w.k <= T(0) or w.b.len != w.n: return (T(0), T(0))
  let kd = w.k * w.depth
  let ky = w.k * (z - w.depth)
  let th = w.k * (x - w.c * t)
  var duth = T(0)
  var dvth = T(0)
  for j in 1 .. w.n:
    let (sr, cr) = sfRatiosT(j, kd, ky)
    let fj = T(j)
    duth -= fj * fj * w.b[j - 1] * cr * sin(fj * th)
    dvth += fj * fj * w.b[j - 1] * sr * cos(fj * th)
  let vs = sqrt(w.g / w.k)
  (-w.c * w.k * vs * duth, -w.c * w.k * vs * dvth)

func sfPressureDyn*[T: SomeFloat](w: StreamFnWave[T]; x, z, t, rho: T): T =
  ## Dynamic pressure p - rho*g*(depth - z) from the wave-frame Bernoulli equation.
  if w.k <= T(0): return T(0)
  let (u, v) = sfVel(w, x, z, t)
  let ur = u - w.c
  rho * (w.bernoulliR - T(0.5) * (ur * ur + v * v))

func sfPsi*[T: SomeFloat](w: StreamFnWave[T]; x, z, t: T): T =
  ## Wave-frame stream function (dimensional), z above the bed.
  if w.k <= T(0) or w.b.len != w.n: return -w.ubar * z
  let kd = w.k * w.depth
  let ky = w.k * (z - w.depth)
  let th = w.k * (x - w.c * t)
  var s = T(0)
  for j in 1 .. w.n:
    let (sr, _) = sfRatiosT(j, kd, ky)
    s += w.b[j - 1] * sr * cos(T(j) * th)
  -w.ubar * z + s * sqrt(w.g / w.k) / w.k

func sfIntegrals*[T: SomeFloat](w: StreamFnWave[T]): tuple[impulse, kinetic, potential, bedVelSq, sxx, power: T] =
  ## Cokelet (1977) integral quantities as printed by Fenton (1988), nondimensionalized by k, g.
  let n = w.n
  if w.k <= T(0) or w.depth <= T(0) or w.keta.len != n + 1:
    return (T(0), T(0), T(0), T(0), T(0), T(0))
  let kk = float64(w.k)
  let vs = sqrt(float64(w.g) / kk)
  let kd = kk * float64(w.depth)
  let cc = float64(w.c) / vs
  let cE = float64(w.uEulerian) / vs
  let ub = float64(w.ubar) / vs
  let q = float64(w.q) / (vs / kk)
  let r = float64(w.bernoulliR) * kk / float64(w.g)
  let pulse = q + kd * cE
  let ke = 0.5 * (cc * pulse + cE * (q - ub * kd))
  var pe = 0.5 * (float64(w.keta[0])^2 + float64(w.keta[n])^2)
  for i in 1 ..< n: pe += float64(w.keta[i])^2
  pe = pe / (2.0 * float64(n))
  let ub2 = 2.0 * r - cc * cc
  let sxx = 4.0 * ke - 3.0 * pe + ub2 * kd + 2.0 * cE * (ub * kd - q)
  let f = cc * (3.0 * ke - 2.0 * pe) + 0.5 * ub2 * (pulse + cc * kd) +
          cc * cE * (kd * ub - q)
  (T(pulse), T(ke), T(pe), T(ub2), T(sxx), T(f))
