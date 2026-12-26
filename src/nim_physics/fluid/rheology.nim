## Non-Newtonian rheology, porous media, thermal/radiative & multiphysics fluid models.
## Delegates all 80+ types and 196 routines to cg/universal_rheology3d_nim/src/rheology3d_lib (v1.20.0).

import std/math
import ../math/[vec3, quat]

import cg/universal_rheology3d_nim/src/rheology3d_lib except
  RheoVec3, RheoQuat,
  DarcyPorousDef, defaultDarcyPorous, evalCarmanKozenyAlpha, evalConstantPorousCoeffs,
  evalBoussinesqAccel, evalMarangoniStressTensor, accumInterfacialCssTensor,
  evalTripleLineYoungForce, solveImplicitDarcyForchheimer,
  symMat3FromPrincipal, solveAnisoDarcyForchheimerCoupled,
  solveAnisoDarcyForchheimerPrincipal, evalVaporBuoyancyAccel,
  evalLocalFluidPressure, evalSecondaryBjerknesTransientPair,
  evalSecondaryBjerknesHarmonicPair

from cg/universal_rheology3d_nim/src/rheology3d_lib as cgRh import nil
export rheology3d_lib except
  RheoVec3, RheoQuat,
  DarcyPorousDef, defaultDarcyPorous, evalCarmanKozenyAlpha, evalConstantPorousCoeffs,
  evalBoussinesqAccel, evalMarangoniStressTensor, accumInterfacialCssTensor,
  evalTripleLineYoungForce, solveImplicitDarcyForchheimer,
  symMat3FromPrincipal, solveAnisoDarcyForchheimerCoupled,
  solveAnisoDarcyForchheimerPrincipal, evalVaporBuoyancyAccel,
  evalLocalFluidPressure, evalSecondaryBjerknesTransientPair,
  evalSecondaryBjerknesHarmonicPair

type
  DarcyPorousDef*[T: SomeFloat] = object
    kind*: DarcyKind
    mushyCoeff*: T
    mushyEps*: T
    permeability*: T
    forchheimer*: T
    permPrincipal*: Vec3[T]
    permOrientation*: Quat[T]
    porosityFeedback*: PorosityFeedbackKind
    porosity0*: T
    porosityMin*: T
    holmesMowKappa*: T
    holmesMowM*: T
    deformPullback*: bool

static:
  doAssert sizeof(DarcyPorousDef[float64]) == sizeof(cgRh.DarcyPorousDef[float64])
  doAssert sizeof(DarcyPorousDef[float32]) == sizeof(cgRh.DarcyPorousDef[float32])
  doAssert offsetOf(DarcyPorousDef[float64], permPrincipal) == offsetOf(cgRh.DarcyPorousDef[float64], permPrincipal)
  doAssert offsetOf(DarcyPorousDef[float64], permOrientation) == offsetOf(cgRh.DarcyPorousDef[float64], permOrientation)
  doAssert offsetOf(DarcyPorousDef[float64], deformPullback) == offsetOf(cgRh.DarcyPorousDef[float64], deformPullback)
  doAssert offsetOf(DarcyPorousDef[float32], permPrincipal) == offsetOf(cgRh.DarcyPorousDef[float32], permPrincipal)
  doAssert offsetOf(DarcyPorousDef[float32], permOrientation) == offsetOf(cgRh.DarcyPorousDef[float32], permOrientation)
  doAssert offsetOf(DarcyPorousDef[float32], deformPullback) == offsetOf(cgRh.DarcyPorousDef[float32], deformPullback)
  doAssert sizeof(Vec3[float64]) == sizeof(cgRh.RheoVec3[float64])
  doAssert sizeof(Vec3[float32]) == sizeof(cgRh.RheoVec3[float32])
  doAssert sizeof(Quat[float64]) == sizeof(cgRh.RheoQuat[float64])
  doAssert sizeof(Quat[float32]) == sizeof(cgRh.RheoQuat[float32])

func toRhV[T: SomeFloat](v: Vec3[T]): cgRh.RheoVec3[T] {.inline.} =
  cgRh.RheoVec3[T](x: v.x, y: v.y, z: v.z)

func fromRhV[T: SomeFloat](v: cgRh.RheoVec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.y, v.z)

func toRhQ[T: SomeFloat](q: Quat[T]): cgRh.RheoQuat[T] {.inline.} =
  cgRh.RheoQuat[T](x: q.x, y: q.y, z: q.z, w: q.w)

func defaultDarcyPorous*[T: SomeFloat](): DarcyPorousDef[T] {.inline.} =
  let d = cgRh.defaultDarcyPorous[T]()
  cast[DarcyPorousDef[T]](d)

func evalCarmanKozenyAlpha*[T: SomeFloat](
  d: DarcyPorousDef[T]; liquidFrac, rho0Rest: T
): T {.inline.} =
  cgRh.evalCarmanKozenyAlpha(cast[cgRh.DarcyPorousDef[T]](d), liquidFrac, rho0Rest)

func evalConstantPorousCoeffs*[T: SomeFloat](
  d: DarcyPorousDef[T]; muFluid, rho0Rest: T
): tuple[alphaD, betaF: T] {.inline.} =
  cgRh.evalConstantPorousCoeffs(cast[cgRh.DarcyPorousDef[T]](d), muFluid, rho0Rest)

func evalBoussinesqAccel*[T: SomeFloat](
  def: ThermalBuoyancyDef[T]; temp: T; gravity: Vec3[T]
): Vec3[T] {.inline.} =
  let r = cgRh.evalBoussinesqAccel(def, temp, gravity.x, gravity.y, gravity.z)
  vec3(r[0], r[1], r[2])

func evalMarangoniStressTensor*[T: SomeFloat](
  def: MarangoniDef[T]; grad1: Vec3[T]; temp, h: T
): SymMat3[T] {.inline.} =
  cgRh.evalMarangoniStressTensor(def, grad1.x, grad1.y, grad1.z, temp, h)

func accumInterfacialCssTensor*[T: SomeFloat](
  pi: var SymMat3[T];
  pair: InterfacialTensionPairDef[T];
  g: Vec3[T];
  temp, h, xi1, gMin: T;
) {.inline.} =
  cgRh.accumInterfacialCssTensor(pi, pair, g.x, g.y, g.z, temp, h, xi1, gMin)

func evalTripleLineYoungForce*[T: SomeFloat](
  vol, sigma, cosTheta, deltaSurf, xiWallTl: T;
  nOut, gWall: Vec3[T];
): Vec3[T] {.inline.} =
  let r = cgRh.evalTripleLineYoungForce(
    vol, sigma, cosTheta, deltaSurf, xiWallTl,
    nOut.x, nOut.y, nOut.z, gWall.x, gWall.y, gWall.z,
  )
  vec3(r[0], r[1], r[2])

func solveImplicitDarcyForchheimer*[T: SomeFloat](
  u: Vec3[T]; dt, alphaD, betaF, sWeight: T
): Vec3[T] {.inline.} =
  let r = cgRh.solveImplicitDarcyForchheimer(u.x, u.y, u.z, dt, alphaD, betaF, sWeight)
  vec3(r[0], r[1], r[2])

func symMat3FromPrincipal*[T: SomeFloat](q: Quat[T]; d1, d2, d3: T): SymMat3[T] {.inline.} =
  cgRh.symMat3FromPrincipal(toRhQ(q), d1, d2, d3)

func solveAnisoDarcyForchheimerCoupled*[T: SomeFloat](
  u0: Vec3[T];
  wEff: SymMat3[T];
  dtMi: T;
  aD: SymMat3[T];
  cf: T;
  gMat: SymMat3[T];
  maxIters: int = 16
): tuple[u1, jImp: Vec3[T]; iters: int] {.inline.} =
  let r = cgRh.solveAnisoDarcyForchheimerCoupled(toRhV(u0), wEff, dtMi, aD, cf, gMat, maxIters)
  (fromRhV(r.u1), fromRhV(r.jImp), r.iters)

func solveAnisoDarcyForchheimerPrincipal*[T: SomeFloat](
  u0: Vec3[T];
  wEff: SymMat3[T];
  dtMi: T;
  qWorld: Quat[T];
  k1, k2, k3, muOverRho0, cf: T;
  maxIters: int = 16
): tuple[u1, jImp: Vec3[T]; iters: int] {.inline.} =
  let r = cgRh.solveAnisoDarcyForchheimerPrincipal(toRhV(u0), wEff, dtMi, toRhQ(qWorld), k1, k2, k3, muOverRho0, cf, maxIters)
  (fromRhV(r.u1), fromRhV(r.jImp), r.iters)

func evalVaporBuoyancyAccel*[T: SomeFloat](
  vp: VaporPlumeDef[T]; fv: T; gravity: Vec3[T]
): Vec3[T] {.inline.} =
  fromRhV(cgRh.evalVaporBuoyancyAccel(vp, fv, toRhV(gravity)))

func evalLocalFluidPressure*[T: SomeFloat](
  cav: CavitationDef[T];
  lamI, vol0, subDt: T;
  velI, uFrame: Vec3[T];
): T {.inline.} =
  cgRh.evalLocalFluidPressure(cav, lamI, vol0, subDt, toRhV(velI), toRhV(uFrame))

func evalSecondaryBjerknesTransientPair*[T: SomeFloat](
  cfg: BjerknesDef[T];
  posI, posJ: Vec3[T];
  rI, rJ, vDotI, vDotJ: T;
): Vec3[T] {.inline.} =
  fromRhV(cgRh.evalSecondaryBjerknesTransientPair(cfg, toRhV(posI), toRhV(posJ), rI, rJ, vDotI, vDotJ))

func evalSecondaryBjerknesHarmonicPair*[T: SomeFloat](
  cloudCfg: BubbleCloudAcousticsDef[T];
  bjCfg: BjerknesDef[T];
  posI, posJ: Vec3[T];
  r0I, r0J, pDriveAmp, omegaDrive: T;
): Vec3[T] {.inline.} =
  fromRhV(cgRh.evalSecondaryBjerknesHarmonicPair(cloudCfg, bjCfg, toRhV(posI), toRhV(posJ), r0I, r0J, pDriveAmp, omegaDrive))
