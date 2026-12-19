import std/[strformat, strutils]
import ../src/pbf_fluid3d_lib

proc main() =
  let sp = 0.05
  var cfg = defaultPbfConfig[float64](sp)
  cfg.substeps = 2
  cfg.iterations = 6
  cfg.vorticityEps = 0.01
  cfg.useSlabSimd = true
  cfg.slabMaxPerParticle = 96'i32

  var fluid = initPbfFluid[float64](cfg, 216)
  fluid.addFluidBox(zeroPbfVec3[float64](), 6, 6, 6)
  let tank = sampleTankBoundary(
    zeroPbfVec3[float64](),
    pbfVec3(0.60, 0.45, 0.30),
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
  var n0 = 0
  for _ in fluid.fluidNeighbors(0): inc n0
  let h = fluidStateHash(fluid)
  echo fmt"Simulated {fluid.pos.len} particles for 20 steps (ContigSlab+4-wide): surge front x={maxX:.3f} m, p0 neighbors={n0}, hash=0x{toHex(h, 16)}"

# Run example
main()
