## Build Slice 58: 3D ship propulsion & maneuvering (propellers, slipstream
## rudders, MMG hull forces, optional cross-flow strips).
##
## Live-imports Cartograph widget universal-marine-propulsion3d-nim (zero shadow
## duplication). Defines PropulsionSystem[T]; the world-coupled evaluation runs
## inside stepMarineSubstep (dynamics/world.nim), where the propulsion wrench is
## added to fHydro/tauHydro right after the Prony radiation block (Note 231 §1).

import std/math
import cg/universal_marine_propulsion3d_nim/src/marine_propulsion3d_lib as prop_lib
import ../math/[vec3, quat]
import ../dynamics/arena
import ../determinism

export prop_lib

type
  PropellerHandle* = distinct int32
  RudderHandle* = distinct int32

const
  NoPropeller* = PropellerHandle(-1)
  NoRudder* = RudderHandle(-1)

func `==`*(a, b: PropellerHandle): bool {.inline.} = int32(a) == int32(b)
func `==`*(a, b: RudderHandle): bool {.inline.} = int32(a) == int32(b)

type
  Propeller*[T: SomeFloat] = object
    body*: BodyHandle
    localPos*: Vec3[T]       ## body frame, relative to the CoM
    axis*: Vec3[T]           ## body frame unit thrust direction (ahead)
    diameter*, wP0*, tP*, xPdash*: T
    curve*: PropellerCurve[T]
    shaftTau*: T
    cmdRps*, rps*: T
    lastThrust*, lastTorque*, lastVa*, lastUR*: T

  Rudder*[T: SomeFloat] = object
    body*: BodyHandle
    prop*: PropellerHandle   ## linked propeller (slipstream source) or NoPropeller
    coeffs*: RudderMmgCoeffs[T]
    maxAngle*, maxRate*: T
    cmdAngle*, angle*: T
    lastFN*, lastUR*, lastAlphaR*: T

  HullModelKind* = enum
    hmNone
    hmMmg

  HullModel*[T: SomeFloat] = object
    body*: BodyHandle
    kind*: HullModelKind
    coeffs*: HullMmgCoeffs[T]
    fwdAxis*, upAxis*, latAxis*: Vec3[T]
    hasCrossFlow*: bool
    crossFlowCd*: T
    nStrips*: int

  PropulsionSystem*[T: SomeFloat] = object
    propellers*: seq[Propeller[T]]
    rudders*: seq[Rudder[T]]
    hulls*: seq[HullModel[T]]
    ## Scratch index lists, rebuilt on attach and after snapshot restore.
    bodyProps*: seq[seq[int32]]
    bodyRudders*: seq[seq[int32]]
    bodyHull*: seq[int32]

func isActive*[T: SomeFloat](sys: PropulsionSystem[T]): bool {.inline.} =
  sys.propellers.len > 0 or sys.rudders.len > 0 or sys.hulls.len > 0

func findHullModel*[T: SomeFloat](sys: PropulsionSystem[T]; body: BodyHandle): int {.inline.} =
  for i in 0 ..< sys.hulls.len:
    if sys.hulls[i].body == body: return i
  -1

proc rebuildPropulsionIndex*[T: SomeFloat](sys: var PropulsionSystem[T]; marineBodies: openArray[BodyHandle]) =
  ## Rebuilds per-marine-body index lists (derived; not serialized).
  sys.bodyProps.setLen(marineBodies.len)
  sys.bodyRudders.setLen(marineBodies.len)
  sys.bodyHull.setLen(marineBodies.len)
  for bi in 0 ..< marineBodies.len:
    sys.bodyProps[bi].setLen(0)
    sys.bodyRudders[bi].setLen(0)
    sys.bodyHull[bi] = -1
    for p in 0 ..< sys.propellers.len:
      if sys.propellers[p].body == marineBodies[bi]: sys.bodyProps[bi].add(int32(p))
    for r in 0 ..< sys.rudders.len:
      if sys.rudders[r].body == marineBodies[bi]: sys.bodyRudders[bi].add(int32(r))
    for hIdx in 0 ..< sys.hulls.len:
      if sys.hulls[hIdx].body == marineBodies[bi]: sys.bodyHull[bi] = int32(hIdx)

func bodyFrameAxes[T: SomeFloat](sys: PropulsionSystem[T]; hullIdx: int;
                                 fwd, up, lat: var Vec3[T]) =
  if hullIdx >= 0 and sys.hulls[hullIdx].kind == hmMmg:
    fwd = sys.hulls[hullIdx].fwdAxis
    up = sys.hulls[hullIdx].upAxis
    lat = sys.hulls[hullIdx].latAxis
  else:
    fwd = vec3(T(1), T(0), T(0))
    up = vec3(T(0), T(1), T(0))
    lat = vec3(T(0), T(0), T(-1))

proc evalPropulsionBody*[T: SomeFloat](
  sys: var PropulsionSystem[T];
  bi: int;
  rot: Quat[T];
  vEval, wEval: Vec3[T];
  rho, h: T;
  forceW, torqueW: var Vec3[T];
  planeForce: var Vec3[T]
) =
  ## Advances shaft/rudder actuators of marine body `bi` by h and accumulates the
  ## propulsion wrench (world frame, about the CoM) into forceW/torqueW.
  ## `planeForce` returns the horizontal-plane wrench in hull axes
  ## (surge force, lateral force, yaw moment about the CoM) for the MMG
  ## frame-coupling correction in stepMarineSubstep.
  if bi >= sys.bodyHull.len: return
  let hullIdx = int(sys.bodyHull[bi])
  let hasProps = sys.bodyProps[bi].len > 0
  let hasRudders = sys.bodyRudders[bi].len > 0
  let hasHull = hullIdx >= 0 and (sys.hulls[hullIdx].kind == hmMmg or sys.hulls[hullIdx].hasCrossFlow)
  if not (hasProps or hasRudders or hasHull): return

  let rotInv = conj(rot)
  let vB = rotate(rotInv, vEval)
  let wB = rotate(rotInv, wEval)
  var fwd, up, lat: Vec3[T]
  sys.bodyFrameAxes(hullIdx, fwd, up, lat)
  let u = dot(vB, fwd)
  let vG = dot(vB, lat)
  let r = dot(wB, up)
  var xG = T(0)
  var lpp = T(0)
  if hullIdx >= 0 and sys.hulls[hullIdx].kind == hmMmg:
    xG = sys.hulls[hullIdx].coeffs.xG
    lpp = sys.hulls[hullIdx].coeffs.lpp
  let vm = vG - xG * r
  let uu = sqrt(u * u + vm * vm)
  let beta = if uu > T(0): arctan2(-vm, u) else: T(0)
  let rDash = if uu > T(0) and lpp > T(0): r * lpp / uu else: T(0)

  var fB = zeroVec3[T]()
  var tB = zeroVec3[T]()
  var yMid = T(0)   # lateral forces acting in the midship frame (moment transfer by xG)
  var nMid = T(0)

  # --- propellers: shaft lag, wake, thrust along the shaft axis at localPos ---
  for pi in sys.bodyProps[bi]:
    template p: untyped = sys.propellers[pi]
    if p.shaftTau > T(0):
      p.rps += (p.cmdRps - p.rps) * (h / (p.shaftTau + h))
    else:
      p.rps = p.cmdRps
    let vp = vB + cross(wB, p.localPos)
    let uShaft = dot(vp, p.axis)
    let wp = effectiveWake(p.wP0, beta, p.xPdash, rDash)
    let va = (T(1) - wp) * uShaft
    let pe = evalPropeller(p.curve, va, p.rps, p.diameter, rho)
    p.lastThrust = pe.thrust
    p.lastTorque = pe.torque
    p.lastVa = va
    let f = p.axis * ((T(1) - p.tP) * pe.thrust)
    fB = fB + f
    tB = tB + cross(p.localPos, f)

  # --- rudders: rate limit, slipstream inflow, MMG normal force ---
  for ri in sys.bodyRudders[bi]:
    template rd: untyped = sys.rudders[ri]
    let target = clamp(rd.cmdAngle, -rd.maxAngle, rd.maxAngle)
    if rd.maxRate > T(0):
      rd.angle += clamp(target - rd.angle, -rd.maxRate * h, rd.maxRate * h)
    else:
      rd.angle = target
    rd.angle = clamp(rd.angle, -rd.maxAngle, rd.maxAngle)
    var uR: T
    let pIdx = int32(rd.prop)
    if pIdx >= 0 and int(pIdx) < sys.propellers.len:
      template p: untyped = sys.propellers[pIdx]
      uR = rudderSlipstreamUR(p.lastVa, p.lastVa, p.rps, p.lastThrust, p.diameter, rho,
        rd.coeffs.kappa, rd.coeffs.etaRatio, rd.coeffs.eps, rd.coeffs.blendCosBeta)
    else:
      uR = u
    rd.lastUR = uR
    let rf = evalRudderMmg(rd.coeffs, rho, uR, uu, beta, rDash, rd.angle)
    rd.lastFN = rf.fN
    rd.lastAlphaR = rf.alphaR
    fB = fB + fwd * rf.x
    yMid += rf.y
    if lpp > T(0):
      nMid += rf.nPerL * lpp
    else:
      # Without an MMG hull the dashed lever arms have no length reference:
      # treat them as dimensional (L = 1).
      nMid += rf.nPerL

  # --- MMG hull forces and optional cross-flow strips ---
  if hullIdx >= 0:
    template hm: untyped = sys.hulls[hullIdx]
    if hm.kind == hmMmg:
      let hf = evalHullMmg(hm.coeffs, rho, u, vm, r)
      fB = fB + fwd * hf.x
      yMid += hf.y
      nMid += hf.nMid
    if hm.hasCrossFlow and hm.kind == hmMmg:
      let cf = evalCrossFlowStrips(rho, hm.crossFlowCd, hm.coeffs.draft, hm.coeffs.lpp,
        hm.nStrips, vm, r)
      yMid += cf.y
      nMid += cf.n

  fB = fB + lat * yMid
  tB = tB + up * (nMid - xG * yMid)
  forceW = forceW + rotate(rot, fB)
  torqueW = torqueW + rotate(rot, tB)
  planeForce = vec3(dot(fB, fwd), yMid, dot(tB, up))

func hashPropulsionSystem*[T: SomeFloat](h: var StateHasher; sys: PropulsionSystem[T]) =
  ## Canonical FNV-1a state hash for an active propulsion system.
  h.updateUint64(0x50524F5035380000'u64)
  h.updateUint64(uint64(sys.propellers.len))
  for p in sys.propellers:
    h.updateUint64(uint64(p.body.index)); h.updateUint64(uint64(p.body.gen))
    h.update(p.localPos); h.update(p.axis)
    h.update(p.diameter); h.update(p.wP0); h.update(p.tP); h.update(p.xPdash)
    h.updateUint64(uint64(ord(p.curve.kind)))
    case p.curve.kind
    of pcFourier4Q:
      for k in 0 .. 20:
        h.update(p.curve.fourier.aT[k]); h.update(p.curve.fourier.bT[k])
        h.update(p.curve.fourier.aQ[k]); h.update(p.curve.fourier.bQ[k])
    of pcQuadraticKT:
      h.update(p.curve.k0); h.update(p.curve.k1); h.update(p.curve.k2)
    h.update(p.shaftTau)
    h.update(p.cmdRps); h.update(p.rps)
    h.update(p.lastThrust); h.update(p.lastTorque); h.update(p.lastVa); h.update(p.lastUR)
  h.updateUint64(uint64(sys.rudders.len))
  for r in sys.rudders:
    h.updateUint64(uint64(r.body.index)); h.updateUint64(uint64(r.body.gen))
    h.updateUint64(cast[uint64](int64(int32(r.prop))))
    let c = r.coeffs
    for x in [c.area, c.fAlpha, c.tR, c.aH, c.xHdash, c.xRdash, c.lRdash, c.gammaMinus,
              c.gammaPlus, c.eps, c.kappa, c.etaRatio, c.blendCosBeta]:
      h.update(x)
    h.update(r.maxAngle); h.update(r.maxRate)
    h.update(r.cmdAngle); h.update(r.angle)
    h.update(r.lastFN); h.update(r.lastUR); h.update(r.lastAlphaR)
  h.updateUint64(uint64(sys.hulls.len))
  for hm in sys.hulls:
    h.updateUint64(uint64(hm.body.index)); h.updateUint64(uint64(hm.body.gen))
    h.updateUint64(uint64(ord(hm.kind)))
    let c = hm.coeffs
    h.update(c.lpp); h.update(c.draft); h.update(c.xG)
    for x in [c.r0, c.xvv, c.xvr, c.xrr, c.xvvvv, c.yv, c.yr, c.yvvv, c.yvvr, c.yvrr, c.yrrr,
              c.nv, c.nr, c.nvvv, c.nvvr, c.nvrr, c.nrrr]:
      h.update(x)
    h.update(hm.fwdAxis); h.update(hm.upAxis); h.update(hm.latAxis)
    h.updateUint64(if hm.hasCrossFlow: 1'u64 else: 0'u64)
    h.update(hm.crossFlowCd)
    h.updateUint64(cast[uint64](int64(hm.nStrips)))
