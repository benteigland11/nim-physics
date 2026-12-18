## Layer 5: Composable 3D Force Fields parameterized over `T: SomeFloat`.
##
## Compile-time separation between:
## - `ConservativeField[T]` / `CompositeConservativeField[T]` (position-only `a(x) = -grad U(x)`,
##   exact analytical potential `evalPotential`, safe for Layer 1 `stepVerlet` and `stepYoshida4`)
## - `DissipativeField[T]` / `CompositeDissipativeField[T]` (velocity-, volume-, or time-dependent
##   drag, wind, vortex, buoyancy — excluded from `stepParticleYoshida4` at compile time because
##   Yoshida4 contains a negative substep `w0 ~ -1.7024 * h < 0`).

import std/math
import ../math/vec3
import ../integrators
import ../dynamics/[arena, world]
import ../soft/soft_body

type
  ConservativeFieldKind* = enum
    cfUniformGravity
    cfPointGravity
    cfHarmonicWell

  ConservativeField*[T: SomeFloat] = object
    case kind*: ConservativeFieldKind
    of cfUniformGravity:
      gravity*: Vec3[T]
    of cfPointGravity:
      center*: Vec3[T]
      gm*: T
      softeningSq*: T
    of cfHarmonicWell:
      wellCenter*: Vec3[T]
      stiffnessPerMass*: T

  CompositeConservativeField*[T: SomeFloat] = object
    fields*: seq[ConservativeField[T]]

  DissipativeFieldKind* = enum
    dfLinearDrag
    dfQuadraticDrag
    dfVortex
    dfBuoyancyPlane

  DissipativeField*[T: SomeFloat] = object
    case kind*: DissipativeFieldKind
    of dfLinearDrag:
      linearCoeff*: T
      flowVel*: Vec3[T]
    of dfQuadraticDrag:
      fluidDensity*: T
      dragCoeff*: T
      crossArea*: T
      windVel*: Vec3[T]
    of dfVortex:
      vortexCenter*: Vec3[T]
      vortexAxis*: Vec3[T]
      swirlStrength*: T
      inflowStrength*: T
      coreRadiusSq*: T
    of dfBuoyancyPlane:
      planeNormal*: Vec3[T]
      planeOffset*: T
      buoyDensity*: T
      buoyGravity*: Vec3[T]
      submergedLinearDrag*: T
      submergedQuadDrag*: T

  CompositeDissipativeField*[T: SomeFloat] = object
    fields*: seq[DissipativeField[T]]

# --- Conservative Field Constructors ---

func uniformGravityField*[T: SomeFloat](g: Vec3[T]): ConservativeField[T] {.inline.} =
  ConservativeField[T](kind: cfUniformGravity, gravity: g)

func pointGravityField*[T: SomeFloat](center: Vec3[T]; gm: T; softeningSq: T = T(1e-4)): ConservativeField[T] {.inline.} =
  ConservativeField[T](kind: cfPointGravity, center: center, gm: gm, softeningSq: max(T(0), softeningSq))

func harmonicWellField*[T: SomeFloat](center: Vec3[T]; stiffnessPerMass: T): ConservativeField[T] {.inline.} =
  ConservativeField[T](kind: cfHarmonicWell, wellCenter: center, stiffnessPerMass: stiffnessPerMass)

func initCompositeConservative*[T: SomeFloat](fields: openArray[ConservativeField[T]] = []): CompositeConservativeField[T] =
  CompositeConservativeField[T](fields: @fields)

# --- Dissipative Field Constructors ---

func linearDragField*[T: SomeFloat](coeff: T; flowVel: Vec3[T] = zeroVec3[T]()): DissipativeField[T] {.inline.} =
  DissipativeField[T](kind: dfLinearDrag, linearCoeff: max(T(0), coeff), flowVel: flowVel)

func quadraticDragField*[T: SomeFloat](
  fluidDensity, dragCoeff, crossArea: T;
  windVel: Vec3[T] = zeroVec3[T]();
): DissipativeField[T] {.inline.} =
  DissipativeField[T](
    kind: dfQuadraticDrag,
    fluidDensity: max(T(0), fluidDensity),
    dragCoeff: max(T(0), dragCoeff),
    crossArea: max(T(0), crossArea),
    windVel: windVel,
  )

func vortexField*[T: SomeFloat](
  center, axis: Vec3[T];
  swirlStrength: T;
  inflowStrength: T = T(0);
  coreRadiusSq: T = T(1e-2);
): DissipativeField[T] {.inline.} =
  DissipativeField[T](
    kind: dfVortex,
    vortexCenter: center,
    vortexAxis: normalize(axis),
    swirlStrength: swirlStrength,
    inflowStrength: inflowStrength,
    coreRadiusSq: max(T(1e-6), coreRadiusSq),
  )

func defaultEarthGravity[T: SomeFloat](): Vec3[T] {.inline.} = vec3(T(0), T(-9.81), T(0))

func buoyancyPlaneField*[T: SomeFloat](
  planeNormal: Vec3[T];
  planeOffset, fluidDensity: T;
  gravity: Vec3[T] = defaultEarthGravity[T]();
  linearDrag: T = T(0);
  quadDrag: T = T(0);
): DissipativeField[T] {.inline.} =
  DissipativeField[T](
    kind: dfBuoyancyPlane,
    planeNormal: normalize(planeNormal),
    planeOffset: planeOffset,
    buoyDensity: max(T(0), fluidDensity),
    buoyGravity: gravity,
    submergedLinearDrag: max(T(0), linearDrag),
    submergedQuadDrag: max(T(0), quadDrag),
  )

func initCompositeDissipative*[T: SomeFloat](fields: openArray[DissipativeField[T]] = []): CompositeDissipativeField[T] =
  CompositeDissipativeField[T](fields: @fields)

# --- Conservative Evaluation & Symplectic Particle Stepping ---

func evalAccel*[T: SomeFloat](f: ConservativeField[T]; x: Vec3[T]): Vec3[T] =
  case f.kind
  of cfUniformGravity:
    f.gravity
  of cfPointGravity:
    let r = x - f.center
    let d2 = lengthSq(r) + f.softeningSq
    let invD = T(1) / sqrt(d2)
    r * (-f.gm * invD * invD * invD)
  of cfHarmonicWell:
    (x - f.wellCenter) * (-f.stiffnessPerMass)

func evalPotential*[T: SomeFloat](f: ConservativeField[T]; x: Vec3[T]): T =
  ## Specific potential energy U(x) per unit mass such that a(x) = -grad U(x).
  case f.kind
  of cfUniformGravity:
    -dot(f.gravity, x)
  of cfPointGravity:
    let r = x - f.center
    -f.gm / sqrt(lengthSq(r) + f.softeningSq)
  of cfHarmonicWell:
    let r = x - f.wellCenter
    T(0.5) * f.stiffnessPerMass * lengthSq(r)

func evalAccel*[T: SomeFloat](cf: CompositeConservativeField[T]; x: Vec3[T]): Vec3[T] =
  result = zeroVec3[T]()
  for i in 0 ..< cf.fields.len:
    result = result + evalAccel(cf.fields[i], x)

func evalPotential*[T: SomeFloat](cf: CompositeConservativeField[T]; x: Vec3[T]): T =
  result = T(0)
  for i in 0 ..< cf.fields.len:
    result += evalPotential(cf.fields[i], x)

proc stepParticleVerlet*[T: SomeFloat](
  state: var ParticleState[T];
  field: ConservativeField[T];
  dt: T;
) =
  ## Zero-allocation 2nd-order Störmer-Verlet on ConservativeField[T].
  let halfH = dt * T(0.5)
  let a0 = evalAccel(field, state.x)
  let vHalf = state.v + a0 * halfH
  state.x = state.x + vHalf * dt
  let a1 = evalAccel(field, state.x)
  state.v = vHalf + a1 * halfH

proc stepParticleVerlet*[T: SomeFloat](
  state: var ParticleState[T];
  field: CompositeConservativeField[T];
  dt: T;
) =
  ## Zero-allocation 2nd-order Störmer-Verlet on CompositeConservativeField[T].
  let halfH = dt * T(0.5)
  let a0 = evalAccel(field, state.x)
  let vHalf = state.v + a0 * halfH
  state.x = state.x + vHalf * dt
  let a1 = evalAccel(field, state.x)
  state.v = vHalf + a1 * halfH

proc stepParticleYoshida4*[T: SomeFloat](
  state: var ParticleState[T];
  field: ConservativeField[T];
  dt: T;
) =
  ## Zero-allocation 4th-order symplectic Yoshida integrator on ConservativeField[T].
  let c1 = T(YoshidaC1) * dt
  let c2 = T(YoshidaC2) * dt
  let d1 = T(YoshidaD1) * dt
  let d2 = T(YoshidaD2) * dt
  state.x = state.x + state.v * c1
  state.v = state.v + evalAccel(field, state.x) * d1
  state.x = state.x + state.v * c2
  state.v = state.v + evalAccel(field, state.x) * d2
  state.x = state.x + state.v * c2
  state.v = state.v + evalAccel(field, state.x) * d1
  state.x = state.x + state.v * c1

proc stepParticleYoshida4*[T: SomeFloat](
  state: var ParticleState[T];
  field: CompositeConservativeField[T];
  dt: T;
) =
  ## Zero-allocation 4th-order symplectic Yoshida integrator on CompositeConservativeField[T].
  let c1 = T(YoshidaC1) * dt
  let c2 = T(YoshidaC2) * dt
  let d1 = T(YoshidaD1) * dt
  let d2 = T(YoshidaD2) * dt
  state.x = state.x + state.v * c1
  state.v = state.v + evalAccel(field, state.x) * d1
  state.x = state.x + state.v * c2
  state.v = state.v + evalAccel(field, state.x) * d2
  state.x = state.x + state.v * c2
  state.v = state.v + evalAccel(field, state.x) * d1
  state.x = state.x + state.v * c1

# --- Dissipative Evaluation & Application ---

func evalDissipativeForce*[T: SomeFloat](
  f: DissipativeField[T];
  pos, vel: Vec3[T];
  mass: T;
  bodyVolume: T = T(0);
  bodyRadius: T = T(0.5);
): Vec3[T] =
  ## Evaluates force F(pos, vel, mass, volume, radius) for a single dissipative field.
  case f.kind
  of dfLinearDrag:
    (vel - f.flowVel) * (-f.linearCoeff * mass)
  of dfQuadraticDrag:
    let vRel = vel - f.windVel
    let spd = length(vRel)
    vRel * (-T(0.5) * f.fluidDensity * f.dragCoeff * f.crossArea * spd)
  of dfVortex:
    let r = pos - f.vortexCenter
    let axial = f.vortexAxis * dot(r, f.vortexAxis)
    let radial = r - axial
    let rSq = lengthSq(radial)
    let tang = cross(f.vortexAxis, radial)
    let denom = rSq + f.coreRadiusSq
    let swirl = tang * (f.swirlStrength / denom)
    let inflow = radial * (-f.inflowStrength / denom)
    (swirl + inflow) * mass
  of dfBuoyancyPlane:
    # Signed height above fluid surface: negative when below surface
    let h = dot(f.planeNormal, pos) - f.planeOffset
    let r = max(T(1e-6), bodyRadius)
    # Linear submerged fraction in [0, 1] across [-r, +r]
    let subFrac = clamp((r - h) / (T(2) * r), T(0), T(1))
    if subFrac <= T(0):
      return zeroVec3[T]()
    # Archimedes upward force = -rho_fluid * V_submerged * g
    let fBuoy = f.buoyGravity * (-f.buoyDensity * bodyVolume * subFrac)
    let spd = length(vel)
    let fDrag = vel * (-(f.submergedLinearDrag * mass + f.submergedQuadDrag * spd) * subFrac)
    fBuoy + fDrag

func evalDissipativeForce*[T: SomeFloat](
  cf: CompositeDissipativeField[T];
  pos, vel: Vec3[T];
  mass: T;
  bodyVolume: T = T(0);
  bodyRadius: T = T(0.5);
): Vec3[T] =
  result = zeroVec3[T]()
  for i in 0 ..< cf.fields.len:
    result = result + evalDissipativeForce(cf.fields[i], pos, vel, mass, bodyVolume, bodyRadius)

proc applyFieldToSoftBody*[T: SomeFloat](
  sb: var SoftBody[T];
  field: CompositeConservativeField[T];
) =
  for i in 0 ..< sb.localPos.len:
    if sb.invMass[i] > T(0):
      sb.extAccel[i] = sb.extAccel[i] + evalAccel(field, sb.origin + sb.localPos[i])

proc applyFieldToSoftBody*[T: SomeFloat](
  sb: var SoftBody[T];
  field: CompositeDissipativeField[T];
) =
  let vRad = max(sb.vertexRadius, T(0.01))
  let vVol = T(4.0 / 3.0) * T(PI) * vRad * vRad * vRad
  for i in 0 ..< sb.localPos.len:
    let w = sb.invMass[i]
    if w > T(0):
      let m = T(1) / w
      let f = evalDissipativeForce(field, sb.origin + sb.localPos[i], sb.vel[i], m, vVol, vRad)
      sb.extAccel[i] = sb.extAccel[i] + f * w

proc applyFieldToWorld*[T: SomeFloat](
  w: var PhysicsWorld[T];
  field: CompositeConservativeField[T];
) =
  for i in 0 ..< w.arena.len:
    if w.arena.sims[i].kind == btDynamic and w.arena.sims[i].invMass > T(0):
      let m = T(1) / w.arena.sims[i].invMass
      let a = evalAccel(field, w.arena.sims[i].pos)
      w.arena.sims[i].force = w.arena.sims[i].force + a * m

proc applyFieldToWorld*[T: SomeFloat](
  w: var PhysicsWorld[T];
  field: CompositeDissipativeField[T];
  bodyVolume: T = T(1);
  bodyRadius: T = T(0.5);
) =
  for i in 0 ..< w.arena.len:
    if w.arena.sims[i].kind == btDynamic and w.arena.sims[i].invMass > T(0):
      let m = T(1) / w.arena.sims[i].invMass
      let f = evalDissipativeForce(
        field,
        w.arena.sims[i].pos,
        w.arena.states[i].linVel,
        m,
        bodyVolume,
        bodyRadius,
      )
      w.arena.sims[i].force = w.arena.sims[i].force + f
