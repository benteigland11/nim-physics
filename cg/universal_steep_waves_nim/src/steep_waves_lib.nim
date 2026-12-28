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
