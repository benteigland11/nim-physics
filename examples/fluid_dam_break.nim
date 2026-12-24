## Example 4: 3D XPBD-PBF Fluid Dam Break (216 Particles in Akinci Tank)
import std/[math, strformat]
import nim_physics

proc main() =
  let sp = 0.05
  var cfg = defaultPbfConfig[float64](sp)
  cfg.supportScale = 2.25
  cfg.substeps = 2
  cfg.iterations = 6

  var fluid = initPbfFluid[float64](cfg, 512)
  fluid.addFluidBox(zeroVec3[float64](), 6, 6, 6)
  let tank = sampleTankBoundary(
    zeroVec3[float64](),
    vec3(16.0 * sp, 10.0 * sp, 6.0 * sp),
    sp,
    layers = 2,
    openTop = true,
  )
  fluid.setStaticBoundaries(tank)

  let nInit = fluid.pos.len
  var maxXInit = 0.0
  for p in fluid.pos:
    if p.x > maxXInit: maxXInit = p.x

  let dt = 1.0 / 60.0
  for _ in 0 ..< 60:
    fluid.step(dt)

  var maxX = 0.0
  var maxSpd = 0.0
  var anyNan = false
  for i in 0 ..< fluid.pos.len:
    let p = fluid.pos[i]
    let v = fluid.vel[i]
    if classify(p.x) in {fcNan, fcInf, fcNegInf} or
       classify(p.y) in {fcNan, fcInf, fcNegInf} or
       classify(p.z) in {fcNan, fcInf, fcNegInf}:
      anyNan = true
    if p.x > maxX: maxX = p.x
    let s = length(v)
    if s > maxSpd: maxSpd = s

  doAssert fluid.pos.len == 216, "Expected 216 particles, got " & $fluid.pos.len
  doAssert not anyNan, "NaN/Inf detected in fluid simulation"
  doAssert maxX > 0.65, "Dam break surge front did not advance: maxX=" & $maxX
  doAssert maxSpd < 5.0, "Fluid velocity blew up: maxSpd=" & $maxSpd

  echo fmt"[fluid_dam_break] PASS: N={nInit}->{fluid.pos.len}, maxX={maxXInit:.3f}->{maxX:.3f} m, maxSpd={maxSpd:.3f} m/s, anyNan={anyNan}"

main()
