## Kernels for variable-mass rigid bodies with liquid tanks and gimbaled engines,
## generic over T: SomeFloat. Vectors are plain array[3, T]; no allocation.
##
## * tankColumnMassProps: mass, centre of mass and diagonal inertia of the liquid
##   column (or of a reduced rigid part of it) in an upright cylinder whose axis is
##   aligned with a body axis; the liquid sits at the tank bottom.
## * liquidSliceCenter: centre of the slice drained between two fill levels.
## * jetDampingImpulse: -dm * rE x (omega x rE) (Thomson / Eke jet damping).
## * thrustAngularImpulse: rE x J.
## * exhaustLedgerStep: momentum book-keeping of the mass that leaves.
## * gimbalStep / gimbalDirection / perpendicularBasis: rate- and angle-limited
##   two-axis gimbal.
## * effectiveExhaustVelocity: w_eff = m1 * dv / dm so that the ledger closes
##   exactly for a finite burn substep.

import std/math

type
  VVec3*[T: SomeFloat] = array[3, T]

  ColumnProps*[T: SomeFloat] = object
    mass*: T            ## mass placed in the column body
    liquidHeight*: T    ## fill height (prop / (rho pi r^2), clamped to the tank height)
    com*: VVec3[T]      ## centre of mass in the body frame
    inertia*: VVec3[T]  ## diagonal inertia about com (body axes)

  ExhaustLedger*[T: SomeFloat] = object
    mass*: T
    linMom*: VVec3[T]
    angMom*: VVec3[T]   ## about the world origin

func vv*[T: SomeFloat](x, y, z: T): VVec3[T] {.inline.} = [x, y, z]
func vAdd*[T: SomeFloat](a, b: VVec3[T]): VVec3[T] {.inline.} = [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
func vSub*[T: SomeFloat](a, b: VVec3[T]): VVec3[T] {.inline.} = [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
func vScale*[T: SomeFloat](a: VVec3[T]; s: T): VVec3[T] {.inline.} = [a[0] * s, a[1] * s, a[2] * s]
func vDot*[T: SomeFloat](a, b: VVec3[T]): T {.inline.} = a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
func vCross*[T: SomeFloat](a, b: VVec3[T]): VVec3[T] {.inline.} =
  [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]

func axisUnit*[T: SomeFloat](axis: int; sign: T): VVec3[T] {.inline.} =
  ## Unit vector sign * e_axis (axis clamped to 0..2).
  result = [T(0), T(0), T(0)]
  result[clamp(axis, 0, 2)] = sign

func liquidHeight*[T: SomeFloat](radius, tankHeight, density, prop: T): T {.inline.} =
  ## Fill height of liquid mass prop in a cylinder, clamped to [0, tankHeight].
  if not (radius > T(0)) or not (density > T(0)) or not (prop > T(0)): return T(0)
  min(prop / (density * T(PI) * radius * radius), tankHeight)

func tankColumnMassProps*[T: SomeFloat](radius, tankHeight, density, prop: T; axis: int; axisSign: T;
                                        center: VVec3[T]; rigidMass: T = T(-1);
                                        rigidOffset: T = T(0)): ColumnProps[T] =
  ## Liquid column of mass prop at the bottom (-axisSign side) of a cylinder centred
  ## at center. With rigidMass >= 0 the column body carries only rigidMass, located
  ## rigidOffset above the liquid centre of mass along +axisSign*axis, with the
  ## frozen-column inertia scaled by rigidMass / prop.
  let a = clamp(axis, 0, 2)
  let hl = liquidHeight(radius, tankHeight, density, prop)
  let up = axisUnit[T](a, axisSign)
  let bottom = vSub(center, vScale(up, tankHeight * T(0.5)))
  let m = if rigidMass >= T(0): rigidMass else: max(prop, T(0))
  result.mass = m
  result.liquidHeight = hl
  result.com = vAdd(bottom, vScale(up, hl * T(0.5) + (if rigidMass >= T(0): rigidOffset else: T(0))))
  let iAx = m * radius * radius * T(0.5)
  let iTr = m * (T(3) * radius * radius + hl * hl) / T(12)
  result.inertia = [iTr, iTr, iTr]
  result.inertia[a] = iAx

func liquidCom*[T: SomeFloat](radius, tankHeight, density, prop: T; axis: int; axisSign: T;
                              center: VVec3[T]): VVec3[T] =
  ## Centre of mass of the full liquid column.
  tankColumnMassProps(radius, tankHeight, density, prop, axis, axisSign, center).com

func liquidSliceCenter*[T: SomeFloat](radius, tankHeight, density, propOld, propNew: T; axis: int;
                                      axisSign: T; center: VVec3[T]): VVec3[T] =
  ## Centre of the liquid slice between the fill levels of propOld and propNew.
  let h0 = liquidHeight(radius, tankHeight, density, propOld)
  let h1 = liquidHeight(radius, tankHeight, density, propNew)
  let up = axisUnit[T](clamp(axis, 0, 2), axisSign)
  let bottom = vSub(center, vScale(up, tankHeight * T(0.5)))
  vAdd(bottom, vScale(up, (h0 + h1) * T(0.5)))

func jetDampingImpulse*[T: SomeFloat](dm: T; rE, omega: VVec3[T]): VVec3[T] {.inline.} =
  ## Angular impulse -dm * rE x (omega x rE) of mass dm leaving at rE (from the CoM).
  vScale(vCross(rE, vCross(omega, rE)), -dm)

func thrustAngularImpulse*[T: SomeFloat](rE, impulse: VVec3[T]): VVec3[T] {.inline.} =
  ## Moment rE x J of a thrust impulse J acting at rE about the CoM.
  vCross(rE, impulse)

func effectiveExhaustVelocity*[T: SomeFloat](massAfter, dv, dm: T): T {.inline.} =
  ## w_eff = m1 dv / dm (tends to the exhaust velocity as the substep shrinks).
  if dm > T(0): massAfter * dv / dm else: T(0)

func exhaustLedgerStep*[T: SomeFloat](ledger: var ExhaustLedger[T]; dm: T; materialVel, thrustImpulse,
                                      exitPoint: VVec3[T]): VVec3[T] =
  ## Mass dm with material velocity materialVel leaves the body while the body receives
  ## thrustImpulse. The exhaust momentum is dm*materialVel - thrustImpulse; its moment
  ## about the origin is taken at exitPoint. Returns the exhaust momentum.
  result = vSub(vScale(materialVel, dm), thrustImpulse)
  ledger.mass += dm
  ledger.linMom = vAdd(ledger.linMom, result)
  ledger.angMom = vAdd(ledger.angMom, vCross(exitPoint, result))

func gimbalStep*[T: SomeFloat](angle, command, rateMax, angleMax, h: T): T {.inline.} =
  ## Moves angle toward command by at most rateMax*h, then clamps to [-angleMax, angleMax].
  let step = max(rateMax, T(0)) * max(h, T(0))
  let lim = max(angleMax, T(0))
  clamp(angle + clamp(command - angle, -step, step), -lim, lim)

func perpendicularBasis*[T: SomeFloat](axis: VVec3[T]): tuple[a1, a2: VVec3[T]] =
  ## Deterministic right-handed orthonormal pair perpendicular to the unit vector axis.
  let ax = [abs(axis[0]), abs(axis[1]), abs(axis[2])]
  let helper = if ax[0] <= ax[1] and ax[0] <= ax[2]: vv(T(1), T(0), T(0))
               elif ax[1] <= ax[2]: vv(T(0), T(1), T(0))
               else: vv(T(0), T(0), T(1))
  var a1 = vCross(axis, helper)
  a1 = vScale(a1, T(1) / sqrt(vDot(a1, a1)))
  (a1: a1, a2: vCross(axis, a1))

func rotateAbout*[T: SomeFloat](v, unitAxis: VVec3[T]; angle: T): VVec3[T] =
  ## Rodrigues rotation of v about unitAxis.
  let c = cos(angle)
  let s = sin(angle)
  vAdd(vAdd(vScale(v, c), vScale(vCross(unitAxis, v), s)), vScale(unitAxis, vDot(unitAxis, v) * (T(1) - c)))

func gimbalDirection*[T: SomeFloat](axis, a1, a2: VVec3[T]; pitch, yaw: T): VVec3[T] =
  ## Thrust direction: axis rotated by pitch about a1, then by yaw about a2.
  rotateAbout(rotateAbout(axis, a1, pitch), a2, yaw)
