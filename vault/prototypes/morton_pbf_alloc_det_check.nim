## Cycle 56 Verification:
## 1. Zero-allocation steady-state check (-d:nimAllocStats) for Morton Z-sort + PbfFluidSystem.step
## 2. Bitwise determinism T=1, 2, 4, 8 with Z-sort K=4 (f32 & f64)
## 3. Empirical test: 1-pass chunked parallel CSR vs current 2-pass parallel CSR at N=32,768 (T=8)
import std/[math, monotimes, times, strformat]
import ../../src/nim_physics/math/vec3
import ../../src/nim_physics/determinism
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

func buildLut8(): array[256, uint32] =
  for i in 0 ..< 256:
    result[i] = uint32(splitBy3(uint32(i)))

const Lut8 = buildLut8()

func encodeMorton3DLut8Full(x, y, z: uint32): uint64 {.inline.} =
  let lo = uint64(Lut8[x and 255'u32]) or (uint64(Lut8[y and 255'u32]) shl 1) or (uint64(Lut8[z and 255'u32]) shl 2)
  let hi = x or y or z
  if hi < 256'u32: return lo
  let mid = uint64(Lut8[(x shr 8) and 255'u32]) or (uint64(Lut8[(y shr 8) and 255'u32]) shl 1) or (uint64(Lut8[(z shr 8) and 255'u32]) shl 2)
  if hi < 65536'u32: return lo or (mid shl 24)
  let top = uint64(Lut8[(x shr 16) and 31'u32]) or (uint64(Lut8[(y shr 16) and 31'u32]) shl 1) or (uint64(Lut8[(z shr 16) and 31'u32]) shl 2)
  lo or (mid shl 24) or (top shl 48)

type
  MortonEntry = object
    key: uint64
    idx: int32
  MortonScratch[T: SomeFloat] = object
    entries: seq[MortonEntry]
    radixScratch: seq[MortonEntry]
    tmpPos: seq[Vec3[T]]
    tmpVel: seq[Vec3[T]]

proc mortonKey(e: MortonEntry): uint64 {.nimcall, gcsafe.} = e.key

proc sortFluidMortonZeroAlloc[T: SomeFloat](f: var PbfFluidSystem[T]; ms: var MortonScratch[T]) =
  let n = f.pos.len
  if n <= 1: return
  if ms.entries.len < n: ms.entries.setLen(n)
  if ms.radixScratch.len < n: ms.radixScratch.setLen(n)
  if ms.tmpPos.len < n: ms.tmpPos.setLen(n)
  if ms.tmpVel.len < n: ms.tmpVel.setLen(n)
  let invH = f.fluidGrid.invH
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
    ms.entries[i] = MortonEntry(key: encodeMorton3DLut8Full(ux, uy, uz), idx: int32(i))
  ms.entries.setLen(n)
  radixSortByKey(ms.entries, ms.radixScratch, mortonKey)
  for i in 0 ..< n:
    let s = int(ms.entries[i].idx)
    ms.tmpPos[i] = f.pos[s]
    ms.tmpVel[i] = f.vel[s]
  for i in 0 ..< n:
    f.pos[i] = ms.tmpPos[i]
    f.vel[i] = ms.tmpVel[i]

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

proc testAllocAndDet[T: SomeFloat]() =
  var base = buildDamBreak[T](12, 12, 12)
  let dt = T(1.0 / 60.0)
  var hashes: array[4, uint64]
  let threads = [1, 2, 4, 8]
  for ti, nt in threads:
    var sim = base
    var ms: MortonScratch[T]
    if nt == 1:
      for s in 0 ..< 16:
        if s mod 4 == 0: sim.sortFluidMortonZeroAlloc(ms)
        sim.step(dt)
    else:
      var fjPool = initForkJoinPool(nt)
      for s in 0 ..< 16:
        if s mod 4 == 0: sim.sortFluidMortonZeroAlloc(ms)
        sim.stepParallel(dt, fjPool)
      fjPool.shutdown()
    hashes[ti] = sim.fluidStateHash()
  doAssert hashes[0] == hashes[1] and hashes[0] == hashes[2] and hashes[0] == hashes[3],
    &"Determinism mismatch for {$T}: {hashes}"
  echo &"Determinism ({$T}, Z-sort K=4, T=1/2/4/8): EXACT ({hashes[0]:#018x})"

  # Steady-state alloc check
  var sim = base
  var ms: MortonScratch[T]
  sim.reserveFluidScratch(sim.pos.len, 64, 64)
  sim.sortFluidMortonZeroAlloc(ms)
  sim.step(dt)
  when defined(nimAllocStats):
    let a0 = getAllocStats()
    for s in 0 ..< 10:
      if s mod 4 == 0: sim.sortFluidMortonZeroAlloc(ms)
      sim.step(dt)
    let a1 = getAllocStats()
    let d = a1 - a0
    echo &"Alloc check ({$T}, 10 steps + 3 Morton sorts): {d}"
    doAssert d == AllocStats()

when isMainModule:
  testAllocAndDet[float32]()
  testAllocAndDet[float64]()
