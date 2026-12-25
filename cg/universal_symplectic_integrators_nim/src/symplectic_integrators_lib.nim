## Generic 3D translational ODE integrators parameterized over T: SomeFloat.
## Provides Semi-implicit Euler (1st order), Stormer-Verlet (2nd order),
## Yoshida 4 (4th order symplectic), and classical RK4 (4th order reference).

import std/math

type
  Vec3*[T: SomeFloat] = object
    x*, y*, z*: T

  State3D*[T: SomeFloat] = object
    pos*, vel*: Vec3[T]

  AccelProc*[T: SomeFloat] = proc (pos: Vec3[T]): Vec3[T] {.closure.}

const
  YoshidaCbrt2* = pow(2.0, 1.0 / 3.0)
  YoshidaW1* = 1.0 / (2.0 - YoshidaCbrt2)
  YoshidaW0* = -YoshidaCbrt2 * YoshidaW1
  YoshidaC1* = YoshidaW1 * 0.5
  YoshidaC2* = (YoshidaW0 + YoshidaW1) * 0.5
  YoshidaD1* = YoshidaW1
  YoshidaD2* = YoshidaW0

func vec3*[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} =
  Vec3[T](x: x, y: y, z: z)

func `+`*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  Vec3[T](x: a.x + b.x, y: a.y + b.y, z: a.z + b.z)

func `-`*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  Vec3[T](x: a.x - b.x, y: a.y - b.y, z: a.z - b.z)

func `*`*[T: SomeFloat](v: Vec3[T]; s: T): Vec3[T] {.inline.} =
  Vec3[T](x: v.x * s, y: v.y * s, z: v.z * s)

func lengthSq*[T: SomeFloat](v: Vec3[T]): T {.inline.} =
  v.x * v.x + v.y * v.y + v.z * v.z

func length*[T: SomeFloat](v: Vec3[T]): T {.inline.} =
  sqrt(lengthSq(v))

proc stepSymplecticEuler*[T: SomeFloat](s: var State3D[T]; accel: AccelProc[T]; dt: T) =
  ## 1st-order semi-implicit (symplectic) Euler step.
  let a = accel(s.pos)
  s.vel = s.vel + a * dt
  s.pos = s.pos + s.vel * dt

proc stepVerlet*[T: SomeFloat](s: var State3D[T]; accel: AccelProc[T]; dt: T) =
  ## 2nd-order symplectic, time-reversible kick-drift-kick Verlet step.
  let halfDt = dt * T(0.5)
  let vHalf = s.vel + accel(s.pos) * halfDt
  s.pos = s.pos + vHalf * dt
  s.vel = vHalf + accel(s.pos) * halfDt

proc stepYoshida4*[T: SomeFloat](s: var State3D[T]; accel: AccelProc[T]; dt: T) =
  ## 4th-order symplectic, time-reversible Yoshida composition step.
  ## Intended for smooth conservative force fields (uses negative substep d2 < 0).
  let c1 = T(YoshidaC1) * dt
  let c2 = T(YoshidaC2) * dt
  let d1 = T(YoshidaD1) * dt
  let d2 = T(YoshidaD2) * dt

  s.pos = s.pos + s.vel * c1
  s.vel = s.vel + accel(s.pos) * d1
  s.pos = s.pos + s.vel * c2
  s.vel = s.vel + accel(s.pos) * d2
  s.pos = s.pos + s.vel * c2
  s.vel = s.vel + accel(s.pos) * d1
  s.pos = s.pos + s.vel * c1

proc stepRK4*[T: SomeFloat](s: var State3D[T]; accel: AccelProc[T]; dt: T) =
  ## 4th-order classical Runge-Kutta step (non-symplectic reference).
  let halfDt = dt * T(0.5)
  let sixthDt = dt / T(6)

  let k1x = s.vel
  let k1v = accel(s.pos)

  let k2x = s.vel + k1v * halfDt
  let k2v = accel(s.pos + k1x * halfDt)

  let k3x = s.vel + k2v * halfDt
  let k3v = accel(s.pos + k2x * halfDt)

  let k4x = s.vel + k3v * dt
  let k4v = accel(s.pos + k3x * dt)

  s.pos = s.pos + (k1x + k2x * T(2) + k3x * T(2) + k4x) * sixthDt
  s.vel = s.vel + (k1v + k2v * T(2) + k3v * T(2) + k4v) * sixthDt

proc stepSymplecticEulerCtx*[T: SomeFloat; Ctx](
  s: var State3D[T];
  ctx: Ctx;
  accel: proc (ctx: Ctx; pos: Vec3[T]): Vec3[T] {.nimcall.};
  dt: T;
) =
  ## Zero-allocation 1st-order semi-implicit (symplectic) Euler step using a nimcall callback.
  let a = accel(ctx, s.pos)
  s.vel = s.vel + a * dt
  s.pos = s.pos + s.vel * dt

proc stepVerletCtx*[T: SomeFloat; Ctx](
  s: var State3D[T];
  ctx: Ctx;
  accel: proc (ctx: Ctx; pos: Vec3[T]): Vec3[T] {.nimcall.};
  dt: T;
) =
  ## Zero-allocation 2nd-order symplectic kick-drift-kick Verlet step using a nimcall callback.
  let halfDt = dt * T(0.5)
  let vHalf = s.vel + accel(ctx, s.pos) * halfDt
  s.pos = s.pos + vHalf * dt
  s.vel = vHalf + accel(ctx, s.pos) * halfDt

proc stepYoshida4Ctx*[T: SomeFloat; Ctx](
  s: var State3D[T];
  ctx: Ctx;
  accel: proc (ctx: Ctx; pos: Vec3[T]): Vec3[T] {.nimcall.};
  dt: T;
) =
  ## Zero-allocation 4th-order symplectic Yoshida composition step using a nimcall callback.
  let c1 = T(YoshidaC1) * dt
  let c2 = T(YoshidaC2) * dt
  let d1 = T(YoshidaD1) * dt
  let d2 = T(YoshidaD2) * dt

  s.pos = s.pos + s.vel * c1
  s.vel = s.vel + accel(ctx, s.pos) * d1
  s.pos = s.pos + s.vel * c2
  s.vel = s.vel + accel(ctx, s.pos) * d2
  s.pos = s.pos + s.vel * c2
  s.vel = s.vel + accel(ctx, s.pos) * d1
  s.pos = s.pos + s.vel * c1

proc stepRK4Ctx*[T: SomeFloat; Ctx](
  s: var State3D[T];
  ctx: Ctx;
  accel: proc (ctx: Ctx; pos: Vec3[T]): Vec3[T] {.nimcall.};
  dt: T;
) =
  ## Zero-allocation 4th-order classical Runge-Kutta step using a nimcall callback.
  let halfDt = dt * T(0.5)
  let sixthDt = dt / T(6)

  let k1x = s.vel
  let k1v = accel(ctx, s.pos)

  let k2x = s.vel + k1v * halfDt
  let k2v = accel(ctx, s.pos + k1x * halfDt)

  let k3x = s.vel + k2v * halfDt
  let k3v = accel(ctx, s.pos + k2x * halfDt)

  let k4x = s.vel + k3v * dt
  let k4v = accel(ctx, s.pos + k3x * dt)

  s.pos = s.pos + (k1x + k2x * T(2) + k3x * T(2) + k4x) * sixthDt
  s.vel = s.vel + (k1v + k2v * T(2) + k3v * T(2) + k4v) * sixthDt
