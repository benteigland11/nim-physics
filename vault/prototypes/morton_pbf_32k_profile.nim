## Cycle 56 Phase Breakdown & 32k Scaling + LUT-8 vs Magic-Bit + 1-Pass vs 2-Pass CSR & Z-Order Locality Audit
import std/[math, monotimes, times, strformat]
import ../../src/nim_physics/math/vec3
import ../../src/nim_physics/parallel/pool
import ../../src/nim_physics/parallel/radix_sort
import ../../src/nim_physics/fluid/kernels
import ../../src/nim_physics/fluid/boundary
import ../../src/nim_physics/fluid/pbf_solver

const MortonMaxCoord = 0x1FFFFF'u32

func splitBy3(a: uint32): uint64 {.inline.} =
  var x = uint64(a and MortonMaxCoord)
  x = (x or (x shl 32)) and 0x001F00000000FFFF'u64
  x = (x or (x shl 16)) and 0x001F0000FF0000FF'u64
  x = (x or (x shl 8))  and 0x100F00F00F00F00F'u64
  x = (x or (x shl 4))  and 0x10C30C30C30C30C3'u64
  x = (x or (x shl 2))  and 0x1249249249249249'u64
  x

# 8-bit LUT (256 entries * 4 bytes = 1 KB, fits in 16 cache lines!)
# Covers full 21 bits with 3 lookups per axis (or 1 lookup for coords < 256)
func buildLut8(): array[256, uint32] =
  for i in 0 ..< 256:
    result[i] = uint32(splitBy3(uint32(i)))

const Lut8 = buildLut8()

func encodeMorton3DLut8Full(x, y, z: uint32): uint64 {.inline.} =
  let lo = uint64(Lut8[x and 255'u32]) or (uint64(Lut8[y and 255'u32]) shl 1) or (uint64(Lut8[z and 255'u32]) shl 2)
  let hi = x or y or z
  if hi < 256'u32:
    return lo
  let mid = uint64(Lut8[(x shr 8) and 255'u32]) or (uint64(Lut8[(y shr 8) and 255'u32]) shl 1) or (uint64(Lut8[(z shr 8) and 255'u32]) shl 2)
  if hi < 65536'u32:
    return lo or (mid shl 24)
  let top = uint64(Lut8[(x shr 16) and 31'u32]) or (uint64(Lut8[(y shr 16) and 31'u32]) shl 1) or (uint64(Lut8[(z shr 16) and 31'u32]) shl 2)
  lo or (mid shl 24) or (top shl 48)

type MortonEntry = object
  key: uint64
  idx: int32

proc mortonKey(e: MortonEntry): uint64 {.nimcall, gcsafe.} = e.key

proc sortFluidMorton[T: SomeFloat](f: var PbfFluidSystem[T]) =
  let n = f.pos.len
  var entries = newSeq[MortonEntry](n)
  var scratch = newSeq[MortonEntry](n)
  let invH = T(1) / f.kernel.h
  var minX = high(int32); var minY = high(int32); var minZ = high(int32)
  for i in 0 ..< n:
    let ix = int32(floor(f.pos[i].x * invH))
    let iy = int32(floor(f.pos[i].y * invH))
    let iz = int32(floor(f.pos[i].z * invH))
    if ix < minX: minX = ix
    if iy < minY: minY = iy
    if iz < minZ: minZ = iz
  for i in 0 ..< n:
    let ux = uint32(min(int64(int32(floor(f.pos[i].x * invH))) - int64(minX), int64(MortonMaxCoord)))
    let uy = uint32(min(int64(int32(floor(f.pos[i].y * invH))) - int64(minY), int64(MortonMaxCoord)))
    let uz = uint32(min(int64(int32(floor(f.pos[i].z * invH))) - int64(minZ), int64(MortonMaxCoord)))
    entries[i] = MortonEntry(key: encodeMorton3DLut8Full(ux, uy, uz), idx: int32(i))
  radixSortByKey(entries, scratch, mortonKey)
  var np = newSeq[Vec3[T]](n)
  var nv = newSeq[Vec3[T]](n)
  for i in 0 ..< n:
    let s = int(entries[i].idx)
    np[i] = f.pos[s]
    nv[i] = f.vel[s]
  f.pos = move(np)
  f.vel = move(nv)

proc shuffleParticles[T: SomeFloat](f: var PbfFluidSystem[T]; seed: uint64 = 0xCAFEBABE'u64) =
  var s = seed
  proc nextRand(): uint64 =
    s = s xor (s shl 13); s = s xor (s shr 7); s = s xor (s shl 17); s
  for i in countdown(f.pos.len - 1, 1):
    let j = int(nextRand() mod uint64(i + 1))
    swap(f.pos[i], f.pos[j])
    swap(f.vel[i], f.vel[j])

proc buildDamBreak[T: SomeFloat](nx, ny, nz: int; spacing: T = T(0.05)): PbfFluidSystem[T] =
  var cfg = defaultPbfConfig[T](spacing)
  cfg.substeps = 2; cfg.iterations = 6
  result = initPbfFluid[T](cfg)
  let bMax = vec3(T(nx) * spacing * T(2.2), T(ny) * spacing * T(1.6), T(nz) * spacing + spacing)
  result.setStaticBoundaries(sampleTankBoundary[T](vec3(T(0), T(0), T(0)), bMax, spacing, layers = 2))
  for iz in 0 ..< nz:
    for iy in 0 ..< ny:
      for ix in 0 ..< nx:
        result.addFluidParticle(vec3(spacing + T(ix) * spacing, spacing + T(iy) * spacing, spacing * T(0.5) + T(iz) * spacing), vec3(T(0), T(0), T(0)))

proc bench32k[T: SomeFloat](nx, ny, nz: int; fjPool: var ForkJoinPool) =
  let n = nx * ny * nz
  echo &"\n=== 32K Scaling ({$T}, N={n}) ==="
  var base = buildDamBreak[T](nx, ny, nz)
  let dt = T(1.0 / 60.0)
  for _ in 0 ..< 5: base.stepParallel(dt, fjPool)

  # Measure Shuffled vs Morton-Sorted on T=1 and T=8, plus breakdown of rebuildGrid + ffCSR + sbCSR
  for mode in 0 .. 1:
    var sim = base
    sim.shuffleParticles()
    let label = if mode == 0: "Shuffled (no Z-sort)" else: "Morton Z-sorted"
    if mode == 1: sim.sortFluidMorton()
    sim.ensureFluidScratch()
    if sim.fluidGrid.tableSize < n * 2:
      sim.fluidGrid = initFluidHashGrid[T](sim.kernel.h, n)
    # Warmup 1 step
    sim.stepParallel(dt, fjPool)

    let t0 = getMonoTime()
    sim.fluidGrid.rebuildFluidGrid(sim.pos)
    let t1 = getMonoTime()
    sim.fluidGrid.queryFluidNeighborsParallel(sim.pos, sim.pos, sim.kernel.h, true, sim.scratch.ffCounts, sim.scratch.ffOff, sim.scratch.ffIdx, fjPool)
    let t2 = getMonoTime()
    sim.staticGrid.queryFluidNeighborsParallel(sim.pos, sim.staticBoundaryPos, sim.kernel.h, false, sim.scratch.sbCounts, sim.scratch.sbOff, sim.scratch.sbIdx, fjPool)
    let t3 = getMonoTime()

    # Full 4-step timing T=8
    let p0 = getMonoTime()
    for _ in 0 ..< 4: sim.stepParallel(dt, fjPool)
    let p1 = getMonoTime()

    # Full 2-step timing T=1
    let s0 = getMonoTime()
    for _ in 0 ..< 2: sim.step(dt)
    let s1 = getMonoTime()

    let rebuildMs = float64((t1 - t0).inNanoseconds) / 1e6
    let ffCsrMs = float64((t2 - t1).inNanoseconds) / 1e6
    let sbCsrMs = float64((t3 - t2).inNanoseconds) / 1e6
    let stepParMs = float64((p1 - p0).inNanoseconds) / 4e6
    let stepSerMs = float64((s1 - s0).inNanoseconds) / 2e6
    echo &"  {label:<22}: T1={stepSerMs:7.2f} ms | T8={stepParMs:6.2f} ms | rebuild={rebuildMs:5.2f} ms | ffCSR(T8)={ffCsrMs:5.2f} ms | sbCSR(T8)={sbCsrMs:5.2f} ms | ffEdges={sim.scratch.ffOff[n]}"

when isMainModule:
  # Verify Lut8 exactness on full 21-bit range
  for x in [0'u32, 1'u32, 255'u32, 256'u32, 65535'u32, 65536'u32, MortonMaxCoord]:
    for y in [0'u32, 1'u32, 255'u32, 256'u32, 65535'u32, 65536'u32, MortonMaxCoord]:
      for z in [0'u32, 1'u32, 255'u32, 256'u32, 65535'u32, 65536'u32, MortonMaxCoord]:
        let a = splitBy3(x) or (splitBy3(y) shl 1) or (splitBy3(z) shl 2)
        let b = encodeMorton3DLut8Full(x, y, z)
        doAssert a == b, &"Mismatch at {x},{y},{z}"
  const N = 1_000_000
  var acc = 0'u64
  let t0 = getMonoTime()
  for i in 0'u32 ..< uint32(N):
    acc = acc xor encodeMorton3DLut8Full(i and 255'u32, (i shr 3) and 255'u32, (i shr 6) and 255'u32)
  let t1 = getMonoTime()
  echo &"Lut8 full-21b (<256 fast path): {float64((t1-t0).inNanoseconds)/float64(N):.2f} ns/op (chk={acc:#x})"

  var fjPool = initForkJoinPool(8)
  bench32k[float32](32, 32, 32, fjPool)
  bench32k[float64](32, 32, 32, fjPool)
  fjPool.shutdown()
