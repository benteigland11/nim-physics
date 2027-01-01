## Lumped fluid-power primitives for coupling hydraulic cylinders to rigid-body solvers.
##
## Pure scalar code over float32/float64, no allocations:
## - regularized turbulent orifice flow with a finite slope at zero pressure drop
## - proportional 4/3 valve opening areas with overlap (deadband) and leakage
## - pressure relief valve with a linear opening ramp between crack and full pressure
## - theta-method chamber coefficients and the resulting velocity-affine actuator row
##   (impulse = h * (f0 - c * v)), with an active-set vapour-pressure floor per chamber
## - elastic storage energy, steady extension speed and locked-valve natural frequency
##
## Sign conventions: chamber A is the cap side (pressure extends the rod), chamber B the
## annulus side; v > 0 is extension; flows are positive into a chamber.

import std/math

type
  ValveAreas*[T: SomeFloat] = object
    pa*, at*, pb*, bt*: T        ## supply->A, A->tank, supply->B, B->tank

  ChamberFlows*[T: SomeFloat] = object
    qA*, gA*: T                  ## net inflow to A and d(qA)/d(pA) (<= 0)
    qB*, gB*: T
    qPA*, qAT*, qPB*, qBT*: T    ## individual orifice flows (signed, positive in the named direction)
    gPA*, gAT*, gPB*, gBT*: T    ## individual orifice conductances d(q)/d(dp) (>= 0)

  StepEnergy*[T: SomeFloat] = object
    ## Energy-consistent booking of one step (joules). supply - throttle = fluid inflow energy;
    ## supply - throttle - rodWork - compression - floorLoss = storage change, to round-off.
    ## compression = -dV*p+^2/(2 beta) (the V p^2/2beta storage form's volume term); floorLoss =
    ## energy discarded when a chamber is held at the cavitation floor (zero otherwise).
    supply*, throttle*, rodWork*, compression*, floorLoss*: T

  ChamberCoeff*[T: SomeFloat] = object
    e*, k*: T                    ## pressure change over the step = e + k * vbar
    fixed*: bool                 ## held at the floor pressure (active set)

  ActuatorRow*[T: SomeFloat] = object
    f0*, c*: T                   ## row impulse over the step = h * (f0 - c * vNew)
    a*, b*: ChamberCoeff[T]

func orificeFlow*[T: SomeFloat](cd, area, rho, dp, pLam: T): T {.inline.} =
  ## Regularized turbulent orifice: cd*area*sqrt(2/rho) * dp / (dp^2 + pLam^2)^(1/4).
  ## Equals the square-root law for |dp| >> pLam and is linear (finite slope) near dp = 0.
  if area <= T(0): return T(0)
  cd * area * sqrt(T(2) / rho) * dp / pow(dp * dp + pLam * pLam, T(0.25))

func orificeConductance*[T: SomeFloat](cd, area, rho, dp, pLam: T): T {.inline.} =
  ## d(orificeFlow)/d(dp) (always >= 0).
  if area <= T(0): return T(0)
  let r = dp * dp + pLam * pLam
  cd * area * sqrt(T(2) / rho) * (pow(r, T(-0.25)) - T(0.5) * dp * dp * pow(r, T(-1.25)))

func valve43Areas*[T: SomeFloat](u, maxArea, overlap, leakArea: T): ValveAreas[T] =
  ## Proportional 4/3 closed-centre valve. u in [-1, 1] (clamped): u > 0 opens supply->A and
  ## B->tank, u < 0 opens supply->B and A->tank. |u| <= overlap is the deadband; the opening
  ## then grows linearly to maxArea at |u| = 1. leakArea is added to every edge.
  let uc = clamp(u, T(-1), T(1))
  let span = T(1) - clamp(overlap, T(0), T(0.999))
  let open = max(abs(uc) - clamp(overlap, T(0), T(0.999)), T(0)) / span * maxArea
  let lk = max(leakArea, T(0))
  if uc >= T(0):
    ValveAreas[T](pa: open + lk, at: lk, pb: lk, bt: open + lk)
  else:
    ValveAreas[T](pa: lk, at: open + lk, pb: open + lk, bt: lk)

func reliefArea*[T: SomeFloat](p, pCrack, pFull, maxArea: T): T {.inline.} =
  ## Relief opening: 0 below pCrack, linear to maxArea at pFull. pCrack <= 0 disables it.
  if pCrack <= T(0) or maxArea <= T(0) or p <= pCrack: return T(0)
  if pFull <= pCrack or p >= pFull: return maxArea
  maxArea * (p - pCrack) / (pFull - pCrack)

func chamberFlows*[T: SomeFloat](pA, pB: T; v: ValveAreas[T]; pSupply, pTank, cd, rho, pLam: T): ChamberFlows[T] =
  ## Net valve flows into both chambers and their pressure derivatives.
  result.qPA = orificeFlow(cd, v.pa, rho, pSupply - pA, pLam)
  result.qAT = orificeFlow(cd, v.at, rho, pA - pTank, pLam)
  result.qPB = orificeFlow(cd, v.pb, rho, pSupply - pB, pLam)
  result.qBT = orificeFlow(cd, v.bt, rho, pB - pTank, pLam)
  result.qA = result.qPA - result.qAT
  result.qB = result.qPB - result.qBT
  result.gPA = orificeConductance(cd, v.pa, rho, pSupply - pA, pLam)
  result.gAT = orificeConductance(cd, v.at, rho, pA - pTank, pLam)
  result.gPB = orificeConductance(cd, v.pb, rho, pSupply - pB, pLam)
  result.gBT = orificeConductance(cd, v.bt, rho, pB - pTank, pLam)
  result.gA = -(result.gPA + result.gAT)
  result.gB = -(result.gPB + result.gBT)

func chamberCoeff*[T: SomeFloat](theta, h, beta, volume, q, g, area, sign: T): ChamberCoeff[T] {.inline.} =
  ## Linearized theta-method continuity for one chamber:
  ## dp = h*beta/V * (q + theta*g*dp - sign*area*vbar). sign = +1 for the cap side (extension
  ## enlarges it), -1 for the annulus side.
  let a = h * beta / volume
  let den = T(1) - theta * a * g
  ChamberCoeff[T](e: a * q / den, k: -sign * a * area / den, fixed: false)

func fixedCoeff*[T: SomeFloat](p, pFloor: T): ChamberCoeff[T] {.inline.} =
  ## Chamber held at the floor pressure for the step (cavitating).
  ChamberCoeff[T](e: pFloor - p, k: T(0), fixed: true)

func actuatorRow*[T: SomeFloat](theta, h: T; pA, pB, areaA, areaB, viscous, vOld: T;
                               a, b: ChamberCoeff[T]): ActuatorRow[T] =
  ## Velocity-affine row for the hydraulic force F = pA*areaA - pB*areaB - viscous*v.
  ## The step impulse is h*((1-theta)*F(old) + theta*F(new)) with pressures following the
  ## chamber coefficients at vbar = theta*vNew + (1-theta)*vOld:
  ## impulse = h*(f0 - c*vNew).
  let K = areaA * a.k - areaB * b.k
  let fOld = pA * areaA - pB * areaB - viscous * vOld
  result.f0 = fOld + theta * (areaA * a.e - areaB * b.e) + theta * (T(1) - theta) * K * vOld + theta * viscous * vOld
  result.c = -theta * theta * K + theta * viscous
  result.a = a
  result.b = b

func rowImpulse*[T: SomeFloat](row: ActuatorRow[T]; h, vNew: T): T {.inline.} =
  h * (row.f0 - row.c * vNew)

func vBar*[T: SomeFloat](theta, vNew, vOld: T): T {.inline.} = theta * vNew + (T(1) - theta) * vOld

func pressuresAt*[T: SomeFloat](row: ActuatorRow[T]; pA, pB, vbar: T): tuple[pA, pB: T] {.inline.} =
  (pA + row.a.e + row.a.k * vbar, pB + row.b.e + row.b.k * vbar)

func solveSingleMass*[T: SomeFloat](row: ActuatorRow[T]; h, mass, vOld, externalForce: T): T {.inline.} =
  ## Exact row solution for one translating mass (no other constraints).
  (mass * vOld + h * (row.f0 + externalForce)) / (mass + h * row.c)

func storageEnergy*[T: SomeFloat](volume, p, beta: T): T {.inline.} =
  ## Elastic fluid energy V p^2 / (2 beta) for a constant bulk modulus.
  volume * p * p / (T(2) * beta)

func lockedFrequency*[T: SomeFloat](beta, areaA, areaB, volumeA, volumeB, mass: T): T =
  ## Natural frequency (Hz) of a mass on a cylinder with both chambers sealed.
  sqrt(beta * (areaA * areaA / volumeA + areaB * areaB / volumeB) / mass) / (T(2) * T(PI))

func steadyExtensionSpeed*[T: SomeFloat](cd, openArea, rho, pSupply, pTank, areaA, areaB, viscous, load: T): T =
  ## Steady extension speed for a fully open valve with pure square-root orifices:
  ## areaA*v = k*sqrt(pS - pA), areaB*v = k*sqrt(pB - pT), pA*areaA - pB*areaB = load + viscous*v.
  ## Returns 0 when the load cannot be lifted.
  let k = cd * openArea * sqrt(T(2) / rho)
  if k <= T(0): return T(0)
  func resid(v: T): T =
    let pa = pSupply - (areaA * v / k) ^ 2
    let pb = pTank + (areaB * v / k) ^ 2
    pa * areaA - pb * areaB - viscous * v - load
  if resid(T(0)) <= T(0): return T(0)
  var lo = T(0)
  var hi = k * sqrt(max(pSupply - pTank, T(0))) / areaA
  for _ in 0 ..< 200:
    let mid = T(0.5) * (lo + hi)
    if resid(mid) > T(0): lo = mid else: hi = mid
  T(0.5) * (lo + hi)

func chamberEnergy[T: SomeFloat](theta, h, beta, vol, volNew, p, pNew, qP, qT, gP, gT, pSupply, pTank, area, sign, vbar: T;
                                 acc: var StepEnergy[T]) =
  let dp = pNew - p
  let pm = T(0.5) * (p + pNew)
  let qPl = qP - theta * gP * dp          # supply-side inflow, linearized as the continuity row used it
  let qTl = qT + theta * gT * dp          # outflow to tank
  acc.supply += h * (pSupply * qPl - pTank * qTl)
  acc.throttle += h * ((pSupply - pm) * qPl + (pm - pTank) * qTl)
  acc.rodWork += h * pm * sign * area * vbar
  acc.compression -= (volNew - vol) * pNew * pNew / (T(2) * beta)
  # a chamber held at the floor does not satisfy continuity: the mismatch is the cavitation loss
  let storage = storageEnergy(volNew, pNew, beta) - storageEnergy(vol, p, beta)
  let booked = h * pm * (qPl - qTl) - h * pm * sign * area * vbar + (volNew - vol) * pNew * pNew / (T(2) * beta)
  acc.floorLoss += booked - storage

func stepEnergy*[T: SomeFloat](theta, h, beta: T; f: ChamberFlows[T]; pA, pB, pANew, pBNew: T;
                              volA, volB, volANew, volBNew, areaA, areaB, pSupply, pTank, vbar: T): StepEnergy[T] =
  ## Exact discrete energy booking for one theta-step (chamber volumes at step start in the
  ## continuity row, flows linearized at the old pressures). Identity per chamber:
  ## V/beta*dp = h*(q_lin - s*A*vbar)  =>  d(V p^2/2beta) = h*pm*(q_lin - s*A*vbar) + dV*p+^2/(2beta).
  chamberEnergy(theta, h, beta, volA, volANew, pA, pANew, f.qPA, f.qAT, f.gPA, f.gAT, pSupply, pTank, areaA, T(1), vbar, result)
  chamberEnergy(theta, h, beta, volB, volBNew, pB, pBNew, f.qPB, f.qBT, f.gPB, f.gBT, pSupply, pTank, areaB, T(-1), vbar, result)
