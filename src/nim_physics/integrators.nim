## Generic 3D translational time integrators parameterized over `T: SomeFloat`.
##
## Ships four integrators for separable Hamiltonians `H = T(p) + V(q)`:
## - `stepSymplecticEuler`: 1st-order symplectic (default for game rigid bodies)
## - `stepVerlet`: 2nd-order symplectic, time-reversible kick-drift-kick
## - `stepYoshida4`: 4th-order symplectic, time-reversible (smooth conservative
##   fields only; NEVER use inside contact pipelines due to negative substep `d2 < 0`)
## - `stepRK4`: 4th-order classical Runge-Kutta (non-symplectic accuracy reference)
##
## Thin zero-duplication wrapper over Cartograph widget
## `cg/universal_symplectic_integrators_nim` v1.1.0 (Build Slice 47 Wave 2), delegating
## through the zero-allocation `step*Ctx` nimcall overloads.

import ./math/vec3
from cg/universal_symplectic_integrators_nim/src/symplectic_integrators_lib as cgSymp import nil

type
  ParticleState*[T: SomeFloat] = object
    x*, v*: Vec3[T]

  AccelFn*[T: SomeFloat] = proc (x: Vec3[T]): Vec3[T] {.closure.}

# Compile-time exact float64 Yoshida 4th-order coefficients (Yoshida 1990, eq. 4.6).
const
  YoshidaCbrt2* = cgSymp.YoshidaCbrt2
  YoshidaW1* = cgSymp.YoshidaW1
  YoshidaW0* = cgSymp.YoshidaW0
  YoshidaC1* = cgSymp.YoshidaC1
  YoshidaC2* = cgSymp.YoshidaC2
  YoshidaD1* = cgSymp.YoshidaD1
  YoshidaD2* = cgSymp.YoshidaD2

proc accelTrampoline[T: SomeFloat](fn: AccelFn[T]; p: cgSymp.Vec3[T]): cgSymp.Vec3[T] {.nimcall.} =
  let r = fn(vec3(p.x, p.y, p.z))
  cgSymp.Vec3[T](x: r.x, y: r.y, z: r.z)

func toCgState[T: SomeFloat](s: ParticleState[T]): cgSymp.State3D[T] {.inline.} =
  cgSymp.State3D[T](
    pos: cgSymp.Vec3[T](x: s.x.x, y: s.x.y, z: s.x.z),
    vel: cgSymp.Vec3[T](x: s.v.x, y: s.v.y, z: s.v.z),
  )

func fromCgState[T: SomeFloat](s: cgSymp.State3D[T]; dst: var ParticleState[T]) {.inline.} =
  dst.x = vec3(s.pos.x, s.pos.y, s.pos.z)
  dst.v = vec3(s.vel.x, s.vel.y, s.vel.z)

proc stepSymplecticEuler*[T: SomeFloat](s: var ParticleState[T]; a: AccelFn[T]; h: T) =
  ## 1st-order semi-implicit (symplectic) Euler:
  ## `v_{n+1} = v_n + h * a(x_n)`, `x_{n+1} = x_n + h * v_{n+1}`.
  var cs = toCgState(s)
  cgSymp.stepSymplecticEulerCtx(cs, a, accelTrampoline[T], h)
  fromCgState(cs, s)

proc stepVerlet*[T: SomeFloat](s: var ParticleState[T]; a: AccelFn[T]; h: T) =
  ## 2nd-order Störmer-Verlet / leapfrog in kick-drift-kick form.
  ## Symplectic and time-reversible for constant step size `h`.
  var cs = toCgState(s)
  cgSymp.stepVerletCtx(cs, a, accelTrampoline[T], h)
  fromCgState(cs, s)

proc stepYoshida4*[T: SomeFloat](s: var ParticleState[T]; a: AccelFn[T]; h: T) =
  ## 4th-order symplectic, time-reversible Yoshida composition (Yoshida 1990).
  ## WARNING: Uses a negative substep (`d2 = w0 < 0`). Only valid for smooth
  ## conservative force fields; never use inside contact/damping pipelines.
  var cs = toCgState(s)
  cgSymp.stepYoshida4Ctx(cs, a, accelTrampoline[T], h)
  fromCgState(cs, s)

proc stepRK4*[T: SomeFloat](s: var ParticleState[T]; a: AccelFn[T]; h: T) =
  ## Classical 4th-order Runge-Kutta (non-symplectic accuracy reference).
  var cs = toCgState(s)
  cgSymp.stepRK4Ctx(cs, a, accelTrampoline[T], h)
  fromCgState(cs, s)
