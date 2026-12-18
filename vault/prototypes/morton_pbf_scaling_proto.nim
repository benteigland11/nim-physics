## Cycle 56 (Slot 0) Prototype: 3D Morton Z-Order Spatial Re-Sorting & Cache-Locality Scaling for XPBD-PBF Fluids
## Benchmarks:
## 1. Magic-bit 64-bit Morton encode/decode vs 10-bit LUT + exactness verification
## 2. Relative min-cell vs fixed-bias radixSortByKey pass count & timing
## 3. Turbulent 3D dam-break (N = 1,728, 8,000, 16,896) in f32 & f64, T=1 & T=8:
##    - Unsorted (turbulent) vs Shuffled vs Periodic Morton Z-sort (K = 1, 8, 16)
##    - Static boundary Morton pre-sort impact
##    - Hash-free Morton binary-search cell-range CSR vs Power-of-two Hash + Z-sort
##    - Bitwise determinism T=1 vs T=2 vs T=4 vs T=8

import std/[math, monotimes, times, strformat]
import ../../src/nim_physics/math/vec3
import ../../src/nim_physics/determinism
import ../../src/nim_physics/parallel/pool
import ../../src/nim_physics/parallel/radix_sort
import ../../src/nim_physics/fluid/kernels
import ../../src/nim_physics/fluid/boundary
import ../../src/nim_physics/fluid/pbf_solver

# --- 1. 3D Morton Encoding / Decoding (21 bits per axis -> 63 bits) ---

const
  MortonMaxCoord* = 0x1FFFFF'u32  # 2^21 - 1 = 2,097,151
  MortonBias* = 1048576'i32       # 2^20

func splitBy3(a: uint32): uint64 {.inline.} =
  ## Spreads the lower 21 bits of a into every 3rd bit of a uint64 (bits 0, 3, 6, ..., 60).
  var x = uint64(a and MortonMaxCoord)
  x = (x or (x shl 32)) and 0x001F00000000FFFF'u64
  x = (x or (x shl 16)) and 0x001F0000FF0000FF'u64
  x = (x or (x shl 8))  and 0x100F00F00F00F00F'u64
  x = (x or (x shl 4))  and 0x10C30C30C30C30C3'u64
  x = (x or (x shl 2))  and 0x1249249249249249'u64
  x

func compactBy3(xIn: uint64): uint32 {.inline.} =
  ## Inverse of splitBy3: extracts bits 0, 3, 6, ..., 60 into lower 21 bits.
  var x = xIn and 0x1249249249249249'u64
  x = (x or (x shr 2))  and 0x10C30C30C30C30C3'u64
  x = (x or (x shr 4))  and 0x100F00F00F00F00F'u64
  x = (x or (x shr 8))  and 0x001F0000FF0000FF'u64
  x = (x or (x shr 16)) and 0x001F00000000FFFF'u64
  x = (x or (x shr 32)) and 0x00000000001FFFFF'u64
  uint32(x)

func encodeMorton3D*(x, y, z: uint32): uint64 {.inline.} =
  splitBy3(x) or (splitBy3(y) shl 1) or (splitBy3(z) shl 2)

func decodeMorton3D*(code: uint64): tuple[x, y, z: uint32] {.inline.} =
  (compactBy3(code), compactBy3(code shr 1), compactBy3(code shr 2))

func encodeMorton3DSigned*(ix, iy, iz: int32): uint64 {.inline.} =
  let ux = uint32(clamp(ix + MortonBias, 0'i32, int32(MortonMaxCoord)))
  let uy = uint32(clamp(iy + MortonBias, 0'i32, int32(MortonMaxCoord)))
  let uz = uint32(clamp(iz + MortonBias, 0'i32, int32(MortonMaxCoord)))
  encodeMorton3D(ux, uy, uz)

func decodeMorton3DSigned*(code: uint64): tuple[x, y, z: int32] {.inline.} =
  let (ux, uy, uz) = decodeMorton3D(code)
  (int32(ux) - MortonBias, int32(uy) - MortonBias, int32(uz) - MortonBias)

func buildLut10(): array[1024, uint32] =
  for i in 0 ..< 1024:
    result[i] = uint32(splitBy3(uint32(i)))

const Lut10 = buildLut10()

func encodeMorton3DLut10(x, y, z: uint32): uint64 {.inline.} =
  uint64(Lut10[x and 1023'u32]) or (uint64(Lut10[y and 1023'u32]) shl 1) or (uint64(Lut10[z and 1023'u32]) shl 2)

type
  MortonEntry = object
    key: uint64
    idx: int32

proc mortonEntryKey(e: MortonEntry): uint64 {.nimcall, gcsafe.} = e.key

type
  MortonScratch[T: SomeFloat] = object
    entries: seq[MortonEntry]
    radixScratch: seq[MortonEntry]
    tmpPos: seq[Vec3[T]]
    tmpVel: seq[Vec3[T]]

proc ensureMortonScratch[T: SomeFloat](ms: var MortonScratch[T]; n: int) =
  if ms.entries.len < n: ms.entries.setLen(n)
  if ms.radixScratch.len < n: ms.radixScratch.setLen(n)
  if ms.tmpPos.len < n: ms.tmpPos.setLen(n)
  if ms.tmpVel.len < n: ms.tmpVel.setLen(n)

proc sortFluidMorton[T: SomeFloat](
  f: var PbfFluidSystem[T];
  ms: var MortonScratch[T];
  useRelativeMin: bool = true;
) =
  let n = f.pos.len
  if n <= 1: return
  ms.ensureMortonScratch(n)
  let invH = f.fluidGrid.invH

  if useRelativeMin:
    var minX = high(int32)
    var minY = high(int32)
    var minZ = high(int32)
    for i in 0 ..< n:
      let ix = int32(floor(f.pos[i].x * invH))
      let iy = int32(floor(f.pos[i].y * invH))
      let iz = int32(floor(f.pos[i].z * invH))
      if ix < minX: minX = ix
      if iy < minY: minY = iy
      if iz < minZ: minZ = iz
    for i in 0 ..< n:
      let ix = int32(floor(f.pos[i].x * invH))
      let iy = int32(floor(f.pos[i].y * invH))
      let iz = int32(floor(f.pos[i].z * invH))
      let ux = uint32(min(int64(ix) - int64(minX), int64(MortonMaxCoord)))
      let uy = uint32(min(int64(iy) - int64(minY), int64(MortonMaxCoord)))
      let uz = uint32(min(int64(iz) - int64(minZ), int64(MortonMaxCoord)))
      ms.entries[i] = MortonEntry(key: encodeMorton3D(ux, uy, uz), idx: int32(i))
  else:
    for i in 0 ..< n:
      let ix = int32(floor(f.pos[i].x * invH))
      let iy = int32(floor(f.pos[i].y * invH))
      let iz = int32(floor(f.pos[i].z * invH))
      ms.entries[i] = MortonEntry(key: encodeMorton3DSigned(ix, iy, iz), idx: int32(i))

  ms.entries.setLen(n)
  radixSortByKey(ms.entries, ms.radixScratch, mortonEntryKey)

  for i in 0 ..< n:
    let src = int(ms.entries[i].idx)
    ms.tmpPos[i] = f.pos[src]
    ms.tmpVel[i] = f.vel[src]
  for i in 0 ..< n:
    f.pos[i] = ms.tmpPos[i]
    f.vel[i] = ms.tmpVel[i]

proc sortStaticBoundaryMorton[T: SomeFloat](f: var PbfFluidSystem[T]) =
  let n = f.staticBoundaryPos.len
  if n <= 1: return
  let invH = T(1) / f.kernel.h
  var entries = newSeq[MortonEntry](n)
  var scratch = newSeq[MortonEntry](n)
  var minX = high(int32); var minY = high(int32); var minZ = high(int32)
  for i in 0 ..< n:
    let ix = int32(floor(f.staticBoundaryPos[i].x * invH))
    let iy = int32(floor(f.staticBoundaryPos[i].y * invH))
    let iz = int32(floor(f.staticBoundaryPos[i].z * invH))
    if ix < minX: minX = ix
    if iy < minY: minY = iy
    if iz < minZ: minZ = iz
  for i in 0 ..< n:
    let ix = int32(floor(f.staticBoundaryPos[i].x * invH))
    let iy = int32(floor(f.staticBoundaryPos[i].y * invH))
    let iz = int32(floor(f.staticBoundaryPos[i].z * invH))
    let ux = uint32(min(int64(ix) - int64(minX), int64(MortonMaxCoord)))
    let uy = uint32(min(int64(iy) - int64(minY), int64(MortonMaxCoord)))
    let uz = uint32(min(int64(iz) - int64(minZ), int64(MortonMaxCoord)))
    entries[i] = MortonEntry(key: encodeMorton3D(ux, uy, uz), idx: int32(i))
  radixSortByKey(entries, scratch, mortonEntryKey)
  var newPos = newSeq[Vec3[T]](n)
  var newPsi = newSeq[T](n)
  for i in 0 ..< n:
    let src = int(entries[i].idx)
    newPos[i] = f.staticBoundaryPos[src]
    newPsi[i] = f.staticBoundaryPsi[src]
  f.staticBoundaryPos = move(newPos)
  f.staticBoundaryPsi = move(newPsi)
  f.staticGridDirty = true

# --- Hash-free Morton Cell-Range CSR (for comparison vs Hash Grid + Z-sort) ---
type
  MortonCellRange = object
    key: uint64
    startIdx: int32
    endIdx: int32

proc buildMortonCellRanges[T: SomeFloat](
  pts: openArray[Vec3[T]];
  invH: T;
  entries: var seq[MortonEntry];
  radixScratch: var seq[MortonEntry];
  ranges: var seq[MortonCellRange];
  minX, minY, minZ: var int32;
) =
  let n = pts.len
  entries.setLen(n)
  minX = high(int32); minY = high(int32); minZ = high(int32)
  for i in 0 ..< n:
    let ix = int32(floor(pts[i].x * invH))
    let iy = int32(floor(pts[i].y * invH))
    let iz = int32(floor(pts[i].z * invH))
    if ix < minX: minX = ix
    if iy < minY: minY = iy
    if iz < minZ: minZ = iz
  for i in 0 ..< n:
    let ix = int32(floor(pts[i].x * invH))
    let iy = int32(floor(pts[i].y * invH))
    let iz = int32(floor(pts[i].z * invH))
    let ux = uint32(min(int64(ix) - int64(minX), int64(MortonMaxCoord)))
    let uy = uint32(min(int64(iy) - int64(minY), int64(MortonMaxCoord)))
    let uz = uint32(min(int64(iz) - int64(minZ), int64(MortonMaxCoord)))
    entries[i] = MortonEntry(key: encodeMorton3D(ux, uy, uz), idx: int32(i))
  radixSortByKey(entries, radixScratch, mortonEntryKey)
  ranges.setLen(0)
  if n == 0: return
  var curKey = entries[0].key
  var curStart = 0'i32
  for i in 1 ..< n:
    if entries[i].key != curKey:
      ranges.add(MortonCellRange(key: curKey, startIdx: curStart, endIdx: int32(i)))
      curKey = entries[i].key
      curStart = int32(i)
  ranges.add(MortonCellRange(key: curKey, startIdx: curStart, endIdx: int32(n)))

func findCellRange(ranges: openArray[MortonCellRange]; key: uint64): int {.inline.} =
  var lo = 0
  var hi = ranges.len - 1
  while lo <= hi:
    let mid = (lo + hi) shr 1
    let mk = ranges[mid].key
    if mk < key: lo = mid + 1
    elif mk > key: hi = mid - 1
    else: return mid
  -1

proc queryMortonBinarySearchCSR[T: SomeFloat](
  pts: openArray[Vec3[T]];
  h: T;
  entries: openArray[MortonEntry];
  ranges: openArray[MortonCellRange];
  minX, minY, minZ: int32;
  counts, offsets, indices: var seq[int32];
) =
  let n = pts.len
  let h2 = h * h
  let invH = T(1) / h
  counts.setLen(n)
  offsets.setLen(n + 1)
  for i in 0 ..< n:
    let p = pts[i]
    let cx = int32(floor(p.x * invH))
    let cy = int32(floor(p.y * invH))
    let cz = int32(floor(p.z * invH))
    var cnt = 0'i32
    for dz in -1'i32 .. 1'i32:
      let oz = int64(cz + dz) - int64(minZ)
      if oz < 0 or oz > int64(MortonMaxCoord): continue
      for dy in -1'i32 .. 1'i32:
        let oy = int64(cy + dy) - int64(minY)
        if oy < 0 or oy > int64(MortonMaxCoord): continue
        for dx in -1'i32 .. 1'i32:
          let ox = int64(cx + dx) - int64(minX)
          if ox < 0 or ox > int64(MortonMaxCoord): continue
          let key = encodeMorton3D(uint32(ox), uint32(oy), uint32(oz))
          let rIdx = findCellRange(ranges, key)
          if rIdx >= 0:
            for k in int(ranges[rIdx].startIdx) ..< int(ranges[rIdx].endIdx):
              let j = entries[k].idx
              if int(j) != i and lengthSq(p - pts[j]) < h2:
                inc cnt
    counts[i] = cnt
  var sum = 0'i32
  for i in 0 ..< n:
    offsets[i] = sum
    sum += counts[i]
  offsets[n] = sum
  if indices.len < int(sum): indices.setLen(int(sum))
  for i in 0 ..< n:
    let p = pts[i]
    let cx = int32(floor(p.x * invH))
    let cy = int32(floor(p.y * invH))
    let cz = int32(floor(p.z * invH))
    var dst = int(offsets[i])
    for dz in -1'i32 .. 1'i32:
      let oz = int64(cz + dz) - int64(minZ)
      if oz < 0 or oz > int64(MortonMaxCoord): continue
      for dy in -1'i32 .. 1'i32:
        let oy = int64(cy + dy) - int64(minY)
        if oy < 0 or oy > int64(MortonMaxCoord): continue
        for dx in -1'i32 .. 1'i32:
          let ox = int64(cx + dx) - int64(minX)
          if ox < 0 or ox > int64(MortonMaxCoord): continue
          let key = encodeMorton3D(uint32(ox), uint32(oy), uint32(oz))
          let rIdx = findCellRange(ranges, key)
          if rIdx >= 0:
            for k in int(ranges[rIdx].startIdx) ..< int(ranges[rIdx].endIdx):
              let j = entries[k].idx
              if int(j) != i and lengthSq(p - pts[j]) < h2:
                indices[dst] = j
                inc dst

# --- Scene Builder: Turbulent 3D Dam-Break ---
proc buildDamBreak[T: SomeFloat](nx, ny, nz: int; spacing: T = T(0.05)): PbfFluidSystem[T] =
  var cfg = defaultPbfConfig[T](spacing)
  cfg.substeps = 2
  cfg.iterations = 6
  result = initPbfFluid[T](cfg)
  let xLen = T(nx) * spacing
  let yLen = T(ny) * spacing
  let zLen = T(nz) * spacing
  let bMin = vec3(T(0), T(0), T(0))
  let bMax = vec3(xLen * T(2.2), yLen * T(1.6), zLen + spacing * T(1.0))
  let bPts = sampleTankBoundary[T](bMin, bMax, spacing, layers = 2)
  result.setStaticBoundaries(bPts)
  let pad = spacing * T(1.0)
  for iz in 0 ..< nz:
    for iy in 0 ..< ny:
      for ix in 0 ..< nx:
        let p = vec3(pad + T(ix) * spacing, pad + T(iy) * spacing, pad * T(0.5) + T(iz) * spacing)
        result.addFluidParticle(p, vec3(T(0), T(0), T(0)))

proc shuffleParticles[T: SomeFloat](f: var PbfFluidSystem[T]; seed: uint64 = 0xDEADBEEF'u64) =
  var s = seed
  proc nextRand(): uint64 =
    s = s xor (s shl 13)
    s = s xor (s shr 7)
    s = s xor (s shl 17)
    s
  let n = f.pos.len
  for i in countdown(n - 1, 1):
    let j = int(nextRand() mod uint64(i + 1))
    swap(f.pos[i], f.pos[j])
    swap(f.vel[i], f.vel[j])

proc testMortonExactnessAndSpeed() =
  echo "=== TEST 1: Morton 3D Exactness & Throughput ==="
  let cornerVals = [0'u32, 1'u32, 2'u32, 1023'u32, 1024'u32, 65535'u32, 1048575'u32, 1048576'u32, MortonMaxCoord]
  for x in cornerVals:
    for y in cornerVals:
      for z in cornerVals:
        let c = encodeMorton3D(x, y, z)
        let (dx, dy, dz) = decodeMorton3D(c)
        doAssert dx == x and dy == y and dz == z, "Unsigned round-trip failed"
  let signedVals = [-1048576'i32, -1000'i32, -1'i32, 0'i32, 1'i32, 1000'i32, 1048575'i32]
  for x in signedVals:
    for y in signedVals:
      for z in signedVals:
        let c = encodeMorton3DSigned(x, y, z)
        let (dx, dy, dz) = decodeMorton3DSigned(c)
        doAssert dx == x and dy == y and dz == z, "Signed round-trip failed"
  echo "Round-trip exactness (unsigned 21-bit & signed [-1048576, 1048575]): PASS"

  const N = 1_000_000
  var acc1 = 0'u64
  let t0 = getMonoTime()
  for i in 0'u32 ..< uint32(N):
    acc1 = acc1 xor encodeMorton3D(i and 1023'u32, (i shr 3) and 1023'u32, (i shr 6) and 1023'u32)
  let t1 = getMonoTime()
  var acc2 = 0'u64
  for i in 0'u32 ..< uint32(N):
    acc2 = acc2 xor encodeMorton3DLut10(i and 1023'u32, (i shr 3) and 1023'u32, (i shr 6) and 1023'u32)
  let t2 = getMonoTime()
  doAssert acc1 == acc2
  let nsMagic = float64((t1 - t0).inNanoseconds) / float64(N)
  let nsLut = float64((t2 - t1).inNanoseconds) / float64(N)
  echo &"Magic-bit 64-bit encode: {nsMagic:.2f} ns/op | 10-bit LUT encode: {nsLut:.2f} ns/op (checksum={acc1:#x})"

proc runScalingBench[T: SomeFloat](label: string; nx, ny, nz: int; warmupSteps: int; benchSteps: int; fjPool: var ForkJoinPool) =
  let n = nx * ny * nz
  echo &"\n=== {label} ({$T}, N={n} = {nx}x{ny}x{nz}) ==="
  var base = buildDamBreak[T](nx, ny, nz)
  let dt = T(1.0 / 60.0)
  for _ in 0 ..< warmupSteps:
    base.stepParallel(dt, fjPool)

  var ms: MortonScratch[T]
  var fTmp = base
  fTmp.shuffleParticles()
  let ts0 = getMonoTime()
  fTmp.sortFluidMorton(ms, useRelativeMin = true)
  let ts1 = getMonoTime()
  fTmp.shuffleParticles()
  let ts2 = getMonoTime()
  fTmp.sortFluidMorton(ms, useRelativeMin = false)
  let ts3 = getMonoTime()
  let sortRelMs = float64((ts1 - ts0).inNanoseconds) / 1e6
  let sortBiasMs = float64((ts3 - ts2).inNanoseconds) / 1e6
  echo &"  Morton sort+permute (N={n}): relativeMin={sortRelMs:.3f} ms | fixedBias={sortBiasMs:.3f} ms ({sortBiasMs/sortRelMs:.2f}x faster)"

  var fCsr = base
  fCsr.shuffleParticles()
  fCsr.sortFluidMorton(ms, useRelativeMin = true)
  fCsr.ensureFluidScratch()
  let h0 = getMonoTime()
  fCsr.fluidGrid.rebuildFluidGrid(fCsr.pos)
  fCsr.fluidGrid.queryFluidNeighbors(fCsr.pos, fCsr.pos, fCsr.kernel.h, true, fCsr.scratch.ffCounts, fCsr.scratch.ffOff, fCsr.scratch.ffIdx)
  let h1 = getMonoTime()
  let hashEdges = int(fCsr.scratch.ffOff[n])

  var bEntries, bScratch: seq[MortonEntry]
  var bRanges: seq[MortonCellRange]
  var bCounts, bOff, bIdx: seq[int32]
  var minX, minY, minZ: int32
  let m0 = getMonoTime()
  buildMortonCellRanges(fCsr.pos, T(1) / fCsr.kernel.h, bEntries, bScratch, bRanges, minX, minY, minZ)
  queryMortonBinarySearchCSR(fCsr.pos, fCsr.kernel.h, bEntries, bRanges, minX, minY, minZ, bCounts, bOff, bIdx)
  let m1 = getMonoTime()
  let mortonEdges = int(bOff[n])
  doAssert hashEdges == mortonEdges, &"Edge mismatch: {hashEdges} vs {mortonEdges}"
  let hashCsrMs = float64((h1 - h0).inNanoseconds) / 1e6
  let bsearchCsrMs = float64((m1 - m0).inNanoseconds) / 1e6
  echo &"  CSR serial (edges={hashEdges}): HashGrid={hashCsrMs:.3f} ms | MortonBSearch={bsearchCsrMs:.3f} ms (HashGrid {bsearchCsrMs/hashCsrMs:.2f}x faster)"

  proc benchMode(name: string; startState: PbfFluidSystem[T]; shuffleFirst: bool; sortCadence: int; sortStatic: bool; parallel: bool; p: var ForkJoinPool) =
    var sim = startState
    if shuffleFirst:
      sim.shuffleParticles()
    if sortStatic:
      sim.sortStaticBoundaryMorton()
    var lms: MortonScratch[T]
    if sortCadence > 0:
      sim.sortFluidMorton(lms, useRelativeMin = true)
    if parallel: sim.stepParallel(dt, p)
    else: sim.step(dt)

    let t0 = getMonoTime()
    for s in 0 ..< benchSteps:
      if sortCadence > 0 and (s mod sortCadence == 0):
        sim.sortFluidMorton(lms, useRelativeMin = true)
      if parallel: sim.stepParallel(dt, p)
      else: sim.step(dt)
    let t1 = getMonoTime()
    let msPerStep = float64((t1 - t0).inNanoseconds) / (1e6 * float64(benchSteps))
    let h = sim.fluidStateHash()
    echo &"  {name:<42}: {msPerStep:7.3f} ms/step  (hash={h:#018x})"

  echo "  --- Serial (T=1) ---"
  benchMode("Natural turbulent (no Z-sort)", base, false, 0, false, false, fjPool)
  benchMode("Shuffled turbulent (no Z-sort)", base, true, 0, false, false, fjPool)
  benchMode("Shuffled + Z-sort K=1", base, true, 1, false, false, fjPool)
  benchMode("Shuffled + Z-sort K=8", base, true, 8, false, false, fjPool)
  benchMode("Shuffled + Z-sort K=8 + StaticZ", base, true, 8, true, false, fjPool)

  echo "  --- Parallel (T=8) ---"
  benchMode("Natural turbulent (no Z-sort)", base, false, 0, false, true, fjPool)
  benchMode("Shuffled turbulent (no Z-sort)", base, true, 0, false, true, fjPool)
  benchMode("Shuffled + Z-sort K=1", base, true, 1, false, true, fjPool)
  benchMode("Shuffled + Z-sort K=8", base, true, 8, false, true, fjPool)
  benchMode("Shuffled + Z-sort K=16", base, true, 16, false, true, fjPool)
  benchMode("Shuffled + Z-sort K=8 + StaticZ", base, true, 8, true, true, fjPool)

proc testDeterminismWithZSort[T: SomeFloat]() =
  var base = buildDamBreak[T](12, 12, 12)
  base.shuffleParticles()
  base.sortStaticBoundaryMorton()
  let dt = T(1.0 / 60.0)
  var hashes: array[4, uint64]
  let threads = [1, 2, 4, 8]
  for ti, nt in threads:
    var sim = base
    var ms: MortonScratch[T]
    if nt == 1:
      for s in 0 ..< 16:
        if s mod 4 == 0: sim.sortFluidMorton(ms, true)
        sim.step(dt)
    else:
      var fjPool = initForkJoinPool(nt)
      for s in 0 ..< 16:
        if s mod 4 == 0: sim.sortFluidMorton(ms, true)
        sim.stepParallel(dt, fjPool)
      fjPool.shutdown()
    hashes[ti] = sim.fluidStateHash()
  doAssert hashes[0] == hashes[1] and hashes[0] == hashes[2] and hashes[0] == hashes[3],
    &"Determinism mismatch for {$T}: {hashes}"
  echo &"Determinism ({$T}, Z-sort K=4, T=1/2/4/8): EXACT ({hashes[0]:#018x})"

when isMainModule:
  testMortonExactnessAndSpeed()
  var fjPool = initForkJoinPool(8)
  runScalingBench[float32]("Small Dam-Break", 12, 12, 12, warmupSteps = 40, benchSteps = 20, fjPool = fjPool)
  runScalingBench[float32]("Medium Dam-Break", 20, 20, 20, warmupSteps = 25, benchSteps = 16, fjPool = fjPool)
  runScalingBench[float32]("Large Dam-Break", 32, 24, 22, warmupSteps = 15, benchSteps = 8, fjPool = fjPool)
  runScalingBench[float64]("Medium Dam-Break", 20, 20, 20, warmupSteps = 20, benchSteps = 12, fjPool = fjPool)
  fjPool.shutdown()
  testDeterminismWithZSort[float32]()
  testDeterminismWithZSort[float64]()
