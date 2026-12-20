import std/math
import std/[strformat, strutils]
import ../src/pbf_fluid3d_lib

proc main() =
  let sp = 0.05
  var cfg = defaultPbfConfig[float64](sp)
  cfg.substeps = 2
  cfg.iterations = 6
  cfg.useSlabSimd = true
  cfg.slabMaxPerParticle = 96'i32
  cfg.enableCfl = true
  cfg.cflMode = pcmFrameLevel

  var fluid = initPbfFluid[float64](cfg, 256)
  let pWater = fluid.addFluidPhase(FluidPhaseDef[float64](restDensity: 1000.0, xsphViscosity: 0.02, vorticityEps: 0.01))
  let pOil = fluid.addFluidPhase(FluidPhaseDef[float64](restDensity: 500.0, xsphViscosity: 0.03, vorticityEps: 0.0))
  fluid.setPhaseCohesion(pWater, pWater, 0.05)
  fluid.addFluidBox(pbfVec3(0.05, 0.05, 0.05), 5, 3, 5, pWater)
  fluid.addFluidBox(pbfVec3(0.05, 0.20, 0.05), 5, 3, 5, pOil)
  let tank = sampleTankBoundary(
    zeroPbfVec3[float64](),
    pbfVec3(0.55, 0.45, 0.35),
    sp, layers = 2, openTop = true,
  )
  fluid.setStaticBoundaries(tank)
  fluid.reserveFluidScratch(fluid.pos.len, tank.len)

  let dt = 1.0 / 60.0
  for _ in 0 ..< 20:
    fluid.step(dt)

  var maxX = 0.0
  for p in fluid.pos:
    if p.x > maxX: maxX = p.x
  let h = fluidStateHash(fluid)
  echo fmt"Simulated {fluid.pos.len} multiphase particles for 20 steps (CFL lastSubsteps={fluid.lastSubsteps}): surge front x={maxX:.3f} m, hash=0x{toHex(h, 16)}"

main()

# v1.8.0: TL-CSS wetting & Robin-Cleary wall conductance
let wet = initPbfWettingModel[float64](0.0728, 45.0 * PI / 180.0)
let fTl = evalPbfTripleLineYoungForce(1e-6, wet.sigma0, cos(wet.contactAngleRad), 100.0, wet.xiWallTl, pbfVec3(0.0, 0.0, 1.0), pbfVec3(-10.0, 0.0, 0.0))
let gRob = evalPbfRobinWallConductance(10.0, 400.0, 50.0, 0.01, 0.5)
echo "v1.8.0 TL-CSS Fz=", fTl.z, " Robin-Cleary G_eff=", gRob
