import pair_events_lib

type
  LinkMetrics = object
    score: float64
    hits: int

proc mergeMetrics(dst: var LinkMetrics; src: LinkMetrics) {.nimcall, gcsafe.} =
  dst.score += src.score
  dst.hits += src.hits

proc main() =
  var tracker = initPairEventTracker[LinkMetrics](16)
  tracker.reserve(16)

  # Frame 1: two pairs become active (one observed twice and merged)
  tracker.beginFrame()
  tracker.addPair(makeCanonicalPairKey(10'u64, 20'u64), LinkMetrics(score: 1.0, hits: 1))
  tracker.addPair(makeCanonicalPairKey(20'u64, 10'u64), LinkMetrics(score: 0.5, hits: 1))
  tracker.addPair(makeCanonicalPairKey(5'u64, 7'u64), LinkMetrics(score: 2.0, hits: 1))
  tracker.finishFrame(mergeMetrics)

  echo "Frame 1: begin=", tracker.frameEvents.beginEvents.len,
       " persist=", tracker.frameEvents.persistEvents.len,
       " end=", tracker.frameEvents.endEvents.len,
       " active=", tracker.activePairs.len

  # Frame 2: (5, 7) ends, (10, 20) persists, (30, 40) begins
  tracker.beginFrame()
  tracker.addPair(makeCanonicalPairKey(10'u64, 20'u64), LinkMetrics(score: 1.2, hits: 1))
  tracker.addPair(makeCanonicalPairKey(30'u64, 40'u64), LinkMetrics(score: 3.4, hits: 1))
  tracker.finishFrame(mergeMetrics)

  echo "Frame 2: begin=", tracker.frameEvents.beginEvents.len,
       " persist=", tracker.frameEvents.persistEvents.len,
       " end=", tracker.frameEvents.endEvents.len,
       " active=", tracker.activePairs.len

main()
