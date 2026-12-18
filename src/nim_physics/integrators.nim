## Generic 3D translational time integrators parameterized over `T: SomeFloat`.
##
## Ships four integrators for separable Hamiltonians `H = T(p) + V(q)`:
## - `stepSymplecticEuler`: 1st-order symplectic (default for game rigid bodies)
## - `stepVerlet`: 2nd-order symplectic, time-reversible kick-drift-kick
## - `stepYoshida4`: 4th-order symplectic, time-reversible (smooth conservative
##   fields only; NEVER use inside contact pipelines due to negative substep `d2 < 0`)
## - `stepRK4`: 4th-order classical Runge-Kutta (non-symplectic accuracy reference)

import std/math
import ./math/vec3

type
  ParticleState*[T: SomeFloat] = object
    x*, v*: Vec3[T]

  AccelFn*[T: SomeFloat] = proc (x: Vec3[T]): Vec3[T] {.closure.}

# Compile-time exact float64 Yoshida 4th-order coefficients (Yoshida 1990, eq. 4.6).
const
  YoshidaCbrt2* = pow(2.0, 1.0 / 3.0)
  YoshidaW1* = 1.0 / (2.0 - YoshidaCbrt2)
  YoshidaW0* = -YoshidaCbrt2 * YoshidaW1
  YoshidaC1* = YoshidaW1 * 0.5
  YoshidaC2* = (YoshidaW0 + YoshidaW1) * 0.5
  YoshidaD1* = YoshidaW1
  YoshidaD2* = YoshidaW0

proc stepSymplecticEuler*[T: SomeFloat](s: var ParticleState[T]; a: AccelFn[T]; h: T) =
  ## 1st-order semi-implicit (symplectic) Euler:
  ## `v_{n+1} = v_n + h * a(x_n)`, `x_{n+1} = x_n + h * v_{n+1}`.
  let acc = a(s.x)
  s.v = s.v + acc * h
  s.x = s.x + s.v * h

proc stepVerlet*[T: SomeFloat](s: var ParticleState[T]; a: AccelFn[T]; h: T) =
  ## 2nd-order Störmer-Verlet / leapfrog in kick-drift-kick form.
  ## Symplectic and time-reversible for constant step size `h`.
  let halfH = h * T(0.5)
  let a0 = a(s.x)
  let vHalf = s.v + a0 * halfH
  s.x = s.x + vHalf * h
  let a1 = a(s.x)
  s.v = vHalf + a1 * halfH

proc stepYoshida4*[T: SomeFloat](s: var ParticleState[T]; a: AccelFn[T]; h: T) =
  ## 4th-order symplectic, time-reversible Yoshida composition (Yoshida 1990).
  ## WARNING: Uses a negative substep (`d2 = w0 < 0`). Only valid for smooth
  ## conservative force fields; never use inside contact/damping pipelines.
  let c1 = T(YoshidaC1) * h
  let c2 = T(YoshidaC2) * h
  let d1 = T(YoshidaD1) * h
  let d2 = T(YoshidaD2) * h

  s.x = s.x + s.v * c1
  s.v = s.v + a(s.x) * d1
  s.x = s.x + s.v * c2
  s.v = s.v + a(s.x) * d2
  s.x = s.x + s.v * c2
  s.v = s.v + a(s.x) * d1
  s.x = s.x + s.v * c1

proc stepRK4*[T: SomeFloat](s: var ParticleState[T]; a: AccelFn[T]; h: T) =
  ## Classical 4th-order Runge-Kutta (non-symplectic accuracy reference).
  let halfH = h * T(0.5)
  let sixthH = h / T(6)

  let k1x = s.v
  let k1v = a(s.x)

  let k2x = s.v + k1v * halfH
  let k2v = a(s.x + k1x * halfH)

  let k3x = s.v + k2v * halfH
  let k3v = a(s.x + k2x * halfH)

  let k4x = s.v + k3v * h
  let k4v = a(s.x + k3x * h)

  s.x = s.x + (k1x + k2x * T(2) + k3x * T(2) + k4x) * sixthH
  s.v = s.v + (k1v + k2v * T(2) + k3v * T(2) + k4v) * sixthH
