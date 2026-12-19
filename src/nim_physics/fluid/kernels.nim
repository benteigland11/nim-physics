## Normalized 3D SPH / XPBD-PBF smoothing kernels parameterized over `T: SomeFloat`.
##
## Supported kernels (support radius `H`, normalized distance `q = r / H in [0, 1]`):
## - `fkWendlandC2` (default): Wendland C2 (Dehnen & Aly 2012) — zero 1/r gradient
##   singularity, provably pairing-free, fastest evaluation.
## - `fkCubicSpline`: Monaghan (1992) M4 cubic spline reference kernel.
## - `fkPoly6Spiky`: Macklin & Muller (2013) Poly6 (W) + Spiky (gradW) pair, with
##   explicit `r <= normEps` guard and `evalScorr` tensile-instability helper.

import std/math
import ../math/vec3

type
  FluidKernelKind* = enum
    fkWendlandC2   ## Default: C2 smooth, zero 1/r singularity, provably pairing-free
    fkCubicSpline  ## Monaghan M4 cubic spline
    fkPoly6Spiky   ## Macklin & Muller (2013) Poly6 (W) + Spiky (gradW) pair

  FluidKernel*[T: SomeFloat] = object
    kind*: FluidKernelKind
    h*: T          ## Support radius H (typically 2.1 * particleSpacing)
    h2*: T
    invH*: T
    cW*: T
    cGradW*: T
    wZero*: T      ## Precomputed W(0, H)

func kernelNormEps[T: SomeFloat](): T {.inline.} =
  when T is float32: T(1e-6)
  else: T(1e-12)

func initFluidKernel*[T: SomeFloat](
  h: T;
  kind: FluidKernelKind = fkWendlandC2;
): FluidKernel[T] =
  ## Precomputes exact 3D normalization constants for support radius `h > 0`.
  assert h > T(0), "FluidKernel support radius h must be positive"
  let piT = T(PI)
  let h2 = h * h
  let h3 = h2 * h
  let invH = T(1) / h
  var cW, cGradW, wZero: T
  case kind
  of fkWendlandC2:
    let h5 = h3 * h2
    cW = T(21) / (T(2) * piT * h3)
    cGradW = T(-210) / (piT * h5)
    wZero = cW
  of fkCubicSpline:
    let h4 = h3 * h
    cW = T(8) / (piT * h3)
    cGradW = T(48) / (piT * h4)
    wZero = cW
  of fkPoly6Spiky:
    let h6 = h3 * h3
    let h9 = h6 * h3
    cW = T(315) / (T(64) * piT * h9)
    cGradW = T(-45) / (piT * h6)
    wZero = cW * h6
  FluidKernel[T](
    kind: kind,
    h: h,
    h2: h2,
    invH: invH,
    cW: cW,
    cGradW: cGradW,
    wZero: wZero,
  )

func evalW*[T: SomeFloat](k: FluidKernel[T]; r: T): T {.inline.} =
  ## Evaluates 3D smoothing kernel `W(r, H)`. Returns 0 for `r >= H`.
  if r >= k.h or r < T(0):
    return T(0)
  case k.kind
  of fkWendlandC2:
    let q = r * k.invH
    let d = T(1) - q
    let d2 = d * d
    k.cW * (d2 * d2) * (T(1) + T(4) * q)
  of fkCubicSpline:
    let q = r * k.invH
    if q <= T(0.5):
      let q2 = q * q
      k.cW * (T(6) * (q2 * q - q2) + T(1))
    else:
      let d = T(1) - q
      k.cW * (T(2) * d * d * d)
  of fkPoly6Spiky:
    let d = k.h2 - r * r
    if d <= T(0): return T(0)
    k.cW * d * d * d

func evalGradW*[T: SomeFloat](k: FluidKernel[T]; rVec: Vec3[T]; r: T): Vec3[T] {.inline.} =
  ## Evaluates 3D smoothing kernel gradient `gradW(rVec, H)` where `rVec = x_i - x_j`
  ## and `r = length(rVec)`. Returns zero vector for `r >= H` or `r <= normEps` (for
  ## kernels with 1/r factor; Wendland C2 has no 1/r singularity).
  if r >= k.h or r < T(0):
    return zeroVec3[T]()
  case k.kind
  of fkWendlandC2:
    let q = r * k.invH
    let d = T(1) - q
    rVec * (k.cGradW * d * d * d)
  of fkCubicSpline:
    if r <= kernelNormEps[T]():
      return zeroVec3[T]()
    let q = r * k.invH
    if q <= T(0.5):
      rVec * (k.cGradW * q * (T(3) * q - T(2)) / r)
    else:
      let d = T(1) - q
      rVec * (k.cGradW * (-(d * d)) / r)
  of fkPoly6Spiky:
    if r <= kernelNormEps[T]():
      return zeroVec3[T]()
    let d = k.h - r
    rVec * (k.cGradW * d * d / r)

func evalScorr*[T: SomeFloat](
  k: FluidKernel[T];
  r: T;
  kTensile: T;
  dqFrac: T = T(0.2);
  nExp: int = 4;
): T {.inline.} =
  ## Macklin & Muller (2013) artificial tensile-instability correction `s_corr`:
  ##   `s_corr = -kTensile * (W(r, H) / W(dqFrac * H, H))^nExp`
  if r >= k.h or kTensile <= T(0):
    return T(0)
  let wDq = evalW(k, dqFrac * k.h)
  if wDq <= kernelNormEps[T]():
    return T(0)
  let ratio = evalW(k, r) / wDq
  var p = T(1)
  for _ in 0 ..< nExp:
    p *= ratio
  -kTensile * p

func evalCohesionC*[T: SomeFloat](r, h: T): T {.inline.} =
  ## Akinci, Akinci & Teschner (2013) Eq. (1) 3D spline cohesion kernel `C(r, h)`.
  ## Returns 0 for `r <= 0` or `r >= h`.
  if r >= h or r <= T(0):
    return T(0)
  let h3 = h * h * h
  let h6 = h3 * h3
  let h9 = h6 * h3
  let norm = T(32) / (T(PI) * h9)
  let d = h - r
  let d3r3 = (d * d * d) * (r * r * r)
  if T(2) * r > h:
    norm * d3r3
  else:
    norm * (T(2) * d3r3 - h6 / T(64))

func evalAdhesionA*[T: SomeFloat](r, h: T): T {.inline.} =
  ## Akinci, Akinci & Teschner (2013) Eq. (7) 3D fluid-solid adhesion kernel `A(r, h)`.
  ## Non-zero on `(h/2, h)`; returns 0 otherwise.
  if r >= h or T(2) * r <= h:
    return T(0)
  let inner = -(T(4) * r * r) / h + T(6) * r - T(2) * h
  if inner <= T(0):
    return T(0)
  let h325 = pow(h, T(3.25))
  (T(0.007) / h325) * pow(inner, T(0.25))
