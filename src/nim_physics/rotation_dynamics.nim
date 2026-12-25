## Generic 3D rigid-body rotational dynamics parameterized over `T: SomeFloat`.
##
## Implements three gyroscopic integration modes:
## - `gmNone`: drop the gyroscopic term (fastest, legacy)
## - `gmImplicitEuler`: Catto (GDC 2015) / Bullet body-frame implicit Euler with
##   configurable Newton iterations (default 1; `|L|`-non-increasing, unconditionally stable)
## - `gmSplitting`: McLachlan (1993) symmetric 2nd-order Lie-Poisson splitting
##   (symplectic, time-reversible, conserves `|L|` and world-frame `L` to rounding)
##
## Thin zero-duplication wrapper over Cartograph widget
## `cg/universal_rigid_rotation_nim` v1.1.0 (Build Slice 47 Wave 2).

import ./math/[vec3, quat]
from cg/universal_rigid_rotation_nim/src/rigid_rotation_lib as cgRot import nil

type
  GyroMode* = enum
    gmNone
    gmImplicitEuler
    gmSplitting

func toCgV[T: SomeFloat](v: Vec3[T]): cgRot.Vec3[T] {.inline.} =
  cgRot.Vec3[T](x: v.x, y: v.y, z: v.z)

func fromCgV[T: SomeFloat](v: cgRot.Vec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.y, v.z)

func toCgQ[T: SomeFloat](q: Quat[T]): cgRot.Quat[T] {.inline.} =
  cgRot.Quat[T](x: q.x, y: q.y, z: q.z, w: q.w)

func fromCgQ[T: SomeFloat](q: cgRot.Quat[T]): Quat[T] {.inline.} =
  quat(q.x, q.y, q.z, q.w)

func eulerRhsBody*[T: SomeFloat](wBody, iBody, torqueBody: Vec3[T]): Vec3[T] {.inline.} =
  ## Evaluates `wDot = I_b^{-1} * (torqueBody - wBody x (I_b * wBody))`
  ## in the body principal frame with diagonal inertia `iBody`.
  fromCgV(cgRot.eulerRhsBody(toCgV(wBody), toCgV(iBody), toCgV(torqueBody)))

func gyroImplicitEulerBody*[T: SomeFloat](
  wBody, iBody: Vec3[T];
  h: T;
  iterations: int = 1
): Vec3[T] =
  ## Catto (2015) / Bullet body-frame implicit Euler for torque-free gyroscopic motion:
  ## solves `f(w) = I_b * (w - w1) + h * (w x (I_b * w)) = 0` via Newton's method.
  ## For `iterations >= 1`, returns updated body-frame angular velocity.
  fromCgV(cgRot.gyroImplicitEulerBody(toCgV(wBody), toCgV(iBody), h, iterations))

func freeRigidSplitStep*[T: SomeFloat](
  q: var Quat[T];
  lBody: var Vec3[T];
  iBody: Vec3[T];
  h: T
) =
  ## McLachlan (1993) symmetric 2nd-order Lie-Poisson splitting:
  ## 1(h/2) -> 2(h/2) -> 3(h) -> 2(h/2) -> 1(h/2).
  ## Symplectic, time-reversible, and conserves `|lBody|` and `R(q) * lBody` to rounding.
  var cq = toCgQ(q)
  var cl = toCgV(lBody)
  cgRot.freeRigidSplitStep(cq, cl, toCgV(iBody), h)
  q = fromCgQ(cq)
  lBody = fromCgV(cl)

func stepRigidRotation*[T: SomeFloat](
  q: var Quat[T];
  wWorld: var Vec3[T];
  iBody: Vec3[T];
  torqueWorld: Vec3[T];
  h: T;
  mode: GyroMode = gmImplicitEuler;
  implicitIterations: int = 1
) =
  ## Advances world-frame orientation `q` and angular velocity `wWorld` by step `h`
  ## for a rigid body with principal diagonal inertia `iBody` under `torqueWorld`.
  var cq = toCgQ(q)
  var cw = toCgV(wWorld)
  cgRot.stepRigidRotation(cq, cw, toCgV(iBody), toCgV(torqueWorld), h,
    cgRot.GyroMode(ord(mode)), implicitIterations)
  q = fromCgQ(cq)
  wWorld = fromCgV(cw)
