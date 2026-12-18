import std/strformat
import ../src/fork_join_pool_lib

type
  ScaleCtx = object
    src: ptr UncheckedArray[float64]
    dst: ptr UncheckedArray[float64]
    factor: float64

proc scaleTask(startIdx, endIdx: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr ScaleCtx](ctx)
  for i in startIdx ..< endIdx:
    c.dst[i] = c.src[i] * c.factor + 1.0

proc main() =
  const N = 4096
  var input = newSeq[float64](N)
  var output = newSeq[float64](N)
  for i in 0 ..< N:
    input[i] = float64(i)

  var pool = initForkJoinPool(4, bmSpinPark)
  var ctx = ScaleCtx(
    src: cast[ptr UncheckedArray[float64]](addr input[0]),
    dst: cast[ptr UncheckedArray[float64]](addr output[0]),
    factor: 2.5,
  )
  pool.parallelFor(N, 128, scaleTask, addr ctx)
  pool.shutdown()

  var checksum = 0.0
  for v in output:
    checksum += v
  echo "Threads: ", pool.threadCount(), " Checksum: ", checksum

main()
