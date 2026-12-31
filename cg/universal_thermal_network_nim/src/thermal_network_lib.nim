## Thermal network: lumped-capacitance heat transfer on a graph of nodes.
##
## Each node has a heat capacity C (J/K) and a temperature (K), optional convection
## (h*A, W/K) and radiation (emissivity*area, m^2) to an ambient temperature, and a heat
## source for the step (J). Edges carry a thermal conductance G (W/K). Reservoir nodes hold
## a fixed temperature. One step is backward Euler, with radiation linearized about the
## start-of-step temperature:
##   (C + dt*(L + hA + 4*eps*sigma*A*Tn^3)) T1 = C*Tn + Q + dt*(hA*Tamb + eps*sigma*A*(3*Tn^4 + Tamb^4)) + dt*G*Tres
## The system is symmetric positive definite and is solved by Jacobi-preconditioned conjugate
## gradients with fixed-order loops (deterministic) and caller-owned scratch (no allocation
## after the first call with a given size). The returned losses are computed from the
## solution itself, so sum(C*(T1-Tn)) = sum(Q) - convection - radiation - reservoir heat
## up to the solver tolerance.
##
## References: Incropera et al., Fundamentals of Heat and Mass Transfer (lumped capacitance);
## Holm, Electric Contacts (constriction resistance 1/(2*a*k)); Blok (1963) heat partition.
## The Hertz contact modulus E* is not provided here; compute it with any Hertz helper.

import std/math

const stefanBoltzmann* = 5.670374419e-8  ## W/(m^2 K^4), CODATA 2018

type
  HeatNode*[T: SomeFloat] = object
    capacity*: T        ## J/K, > 0 unless reservoir
    temperature*: T     ## K
    reservoir*: bool    ## fixed temperature (infinite capacity)
    convectionHA*: T    ## W/K
    radiationEpsA*: T   ## emissivity * area, m^2
    source*: T          ## heat added during the step, J

  HeatEdge*[T: SomeFloat] = object
    a*, b*: int32
    conductance*: T     ## W/K, >= 0

  HeatScratch*[T: SomeFloat] = object
    diag, rhs, x, r, z, p, ap: seq[T]

  HeatSolveStats*[T: SomeFloat] = object
    iterations*: int
    converged*: bool
    residual*: T         ## final ||r|| / ||r0|| (initial residual from the start-of-step temperatures)
    convectionLoss*: T   ## J leaving to ambient by convection this step
    radiationLoss*: T    ## J leaving to ambient by radiation this step
    reservoirHeat*: T    ## J flowing into reservoir nodes this step
    sourceHeat*: T       ## J of sources applied to non-reservoir nodes

func effusivity*[T: SomeFloat](conductivity, density, heatCapacity: T): T {.inline.} =
  ## Thermal effusivity sqrt(k*rho*cp).
  sqrt(max(conductivity * density * heatCapacity, T(0)))

func effusivitySplit*[T: SomeFloat](eA, eB: T): T {.inline.} =
  ## Fraction of frictional heat entering side A (Blok partition by effusivity).
  let s = eA + eB
  if s > T(0): eA / s else: T(0.5)

func effectiveCurvatureRadius*[T: SomeFloat](curvatureA, curvatureB, flatRadius: T): T {.inline.} =
  ## R* = 1/(kappaA + kappaB); two flat features use flatRadius.
  let k = curvatureA + curvatureB
  if k > T(0): T(1) / k else: flatRadius

func hertzSpotRadius*[T: SomeFloat](force, effRadius, effModulus: T): T {.inline.} =
  ## Hertz contact radius a = (3*F*R*/(4*E*))^(1/3); 0 for non-positive force.
  if force <= T(0) or effRadius <= T(0) or effModulus <= T(0): T(0)
  else: cbrt(T(3) * force * effRadius / (T(4) * effModulus))

func constrictionConductance*[T: SomeFloat](spotRadius, kA, kB: T): T {.inline.} =
  ## Steady constriction conductance 2*a*ks of a circular spot between two half-spaces,
  ## ks = 2*kA*kB/(kA+kB).
  let s = kA + kB
  if s <= T(0) or spotRadius <= T(0): T(0)
  else: T(2) * spotRadius * (T(2) * kA * kB / s)

func biotNumber*[T: SomeFloat](h, characteristicLength, conductivity: T): T {.inline.} =
  ## Bi = h*Lc/k; lumped capacitance is accurate for Bi < 0.1.
  if conductivity > T(0): h * characteristicLength / conductivity else: T(Inf)

func lumpedCooling*[T: SomeFloat](t0, ambient, tau, time: T): T {.inline.} =
  ## Closed form T(t) = Tamb + (T0 - Tamb)*exp(-t/tau).
  ambient + (t0 - ambient) * exp(-time / tau)

func twoBodyEquilibrium*[T: SomeFloat](cA, tA, cB, tB: T): T {.inline.} =
  ## Final common temperature of two isolated bodies.
  (cA * tA + cB * tB) / (cA + cB)

func radiativeCooling*[T: SomeFloat](t0, capacity, epsArea, time: T): T {.inline.} =
  ## Closed form for pure radiation into 0 K: T = (T0^-3 + 3*eps*sigma*A*t/C)^(-1/3).
  pow(pow(t0, T(-3)) + T(3) * epsArea * T(stefanBoltzmann) * time / capacity, T(-1) / T(3))

proc reserve*[T: SomeFloat](s: var HeatScratch[T]; n: int) =
  ## Sizes the scratch buffers (allocation happens only when n grows).
  if s.diag.len != n:
    s.diag.setLen(n); s.rhs.setLen(n); s.x.setLen(n); s.r.setLen(n)
    s.z.setLen(n); s.p.setLen(n); s.ap.setLen(n)

proc applyA[T](nodes: openArray[HeatNode[T]]; edges: openArray[HeatEdge[T]]; dt: T;
               s: var HeatScratch[T]; v: seq[T]; outv: var seq[T]) =
  for i in 0 ..< nodes.len:
    outv[i] = s.diag[i] * v[i]
  for e in edges:
    let a = int(e.a)
    let b = int(e.b)
    if a == b or e.conductance <= T(0): continue
    if nodes[a].reservoir or nodes[b].reservoir: continue
    let g = dt * e.conductance
    outv[a] -= g * v[b]
    outv[b] -= g * v[a]

proc solveImplicitHeat*[T: SomeFloat](nodes: var openArray[HeatNode[T]]; edges: openArray[HeatEdge[T]];
                                      ambient, dt, relTol: T; maxIter: int;
                                      s: var HeatScratch[T]): HeatSolveStats[T] =
  ## Advances every node temperature by one backward-Euler step of length dt and clears
  ## the node sources. Returns iteration count, convergence and the step's heat flows.
  let n = nodes.len
  s.reserve(n)
  let sig = T(stefanBoltzmann)
  let amb4 = ambient * ambient * ambient * ambient
  for i in 0 ..< n:
    let nd = nodes[i]
    if nd.reservoir:
      s.diag[i] = T(1)
      s.rhs[i] = nd.temperature
      continue
    let tn = nd.temperature
    let tn3 = tn * tn * tn
    s.diag[i] = nd.capacity + dt * (nd.convectionHA + T(4) * nd.radiationEpsA * sig * tn3)
    s.rhs[i] = nd.capacity * tn + nd.source +
               dt * (nd.convectionHA * ambient + nd.radiationEpsA * sig * (T(3) * tn3 * tn + amb4))
    result.sourceHeat += nd.source
  for e in edges:
    let a = int(e.a)
    let b = int(e.b)
    if a == b or e.conductance <= T(0): continue
    let g = dt * e.conductance
    let ra = nodes[a].reservoir
    let rb = nodes[b].reservoir
    if ra and rb: continue
    if not ra: s.diag[a] += g
    if not rb: s.diag[b] += g
    if ra: s.rhs[b] += g * nodes[a].temperature
    if rb: s.rhs[a] += g * nodes[b].temperature
  # Conjugate gradients from the start-of-step temperatures.
  for i in 0 ..< n:
    s.x[i] = nodes[i].temperature
  applyA(nodes, edges, dt, s, s.x, s.ap)
  var rz = T(0)
  var rr = T(0)
  for i in 0 ..< n:
    s.r[i] = s.rhs[i] - s.ap[i]
    s.z[i] = s.r[i] / s.diag[i]
    s.p[i] = s.z[i]
    rz += s.r[i] * s.z[i]
    rr += s.r[i] * s.r[i]
  # Converge relative to the initial residual (the step's heat imbalance), not to ||rhs||,
  # which is dominated by C*Tn and would hide small per-step heat in float32.
  let r0 = sqrt(rr)
  let target = relTol * r0
  var it = 0
  while sqrt(rr) > target and it < maxIter:
    applyA(nodes, edges, dt, s, s.p, s.ap)
    var pap = T(0)
    for i in 0 ..< n: pap += s.p[i] * s.ap[i]
    if pap <= T(0): break
    let alpha = rz / pap
    rr = T(0)
    var rzNew = T(0)
    for i in 0 ..< n:
      s.x[i] += alpha * s.p[i]
      s.r[i] -= alpha * s.ap[i]
      s.z[i] = s.r[i] / s.diag[i]
      rr += s.r[i] * s.r[i]
      rzNew += s.r[i] * s.z[i]
    let beta = rzNew / rz
    rz = rzNew
    for i in 0 ..< n: s.p[i] = s.z[i] + beta * s.p[i]
    inc it
  result.iterations = it
  result.residual = (if r0 > T(0): sqrt(rr) / r0 else: T(0))
  result.converged = sqrt(rr) <= target
  # Heat flows from the solution, then commit.
  for i in 0 ..< n:
    let nd = nodes[i]
    if nd.reservoir: continue
    let t1 = s.x[i]
    let tn = nd.temperature
    let tn3 = tn * tn * tn
    result.convectionLoss += dt * nd.convectionHA * (t1 - ambient)
    result.radiationLoss += dt * nd.radiationEpsA * sig * (T(4) * tn3 * t1 - T(3) * tn3 * tn - amb4)
  for e in edges:
    let a = int(e.a)
    let b = int(e.b)
    if a == b or e.conductance <= T(0): continue
    let ra = nodes[a].reservoir
    let rb = nodes[b].reservoir
    if ra == rb: continue
    if rb: result.reservoirHeat += dt * e.conductance * (s.x[a] - nodes[b].temperature)
    else: result.reservoirHeat += dt * e.conductance * (s.x[b] - nodes[a].temperature)
  for i in 0 ..< n:
    if not nodes[i].reservoir: nodes[i].temperature = s.x[i]
    nodes[i].source = T(0)
