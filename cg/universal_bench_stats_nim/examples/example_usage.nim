import std/[monotimes, times]
import ../src/bench_stats_lib

proc main() =
  var samples = newSeq[float64](25)
  var sink = 0.0
  for i in 0 ..< samples.len:
    let t0 = getMonoTime()
    var acc = 0.0
    for k in 1 .. 5000:
      acc += 1.0 / float64(k + i)
    sink += acc
    let t1 = getMonoTime()
    samples[i] = float64(inNanoseconds(t1 - t0)) * 1e-6

  let stats = computeBenchStats(samples)
  echo formatMarkdownHeader()
  echo formatMarkdownSeparator()
  echo formatMarkdownRow("harmonic_loop", "f64", stats, 0.0, "00000000")
  echo "Sink: ", formatFixed(sink, 6)

main()
