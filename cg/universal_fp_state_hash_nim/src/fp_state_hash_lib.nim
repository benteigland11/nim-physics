## Canonical 64-bit FNV-1a floating-point state hasher.
## Normalizes IEEE-754 -0.0 to +0.0 before hashing raw bit representations.

const
  FnvOffsetBasis64* = 0xcbf29ce484222325'u64
  FnvPrime64* = 0x100000001b3'u64

type
  FpStateHasher* = object
    state: uint64

func initFpStateHasher*(seed: uint64 = FnvOffsetBasis64): FpStateHasher {.inline.} =
  ## Initializes a canonical FNV-1a 64-bit floating-point state hasher.
  FpStateHasher(state: seed)

func mixBytes(h: var uint64; bits: uint64; nBytes: static[int]) {.inline.} =
  var v = bits
  for _ in 0 ..< nBytes:
    h = h xor (v and 0xff'u64)
    h = h * FnvPrime64
    v = v shr 8

func updateUint64*(h: var FpStateHasher; value: uint64) {.inline.} =
  ## Mixes a 64-bit unsigned integer into the hash state.
  mixBytes(h.state, value, 8)

func updateFloat*[T: SomeFloat](h: var FpStateHasher; value: T) {.inline.} =
  ## Mixes an IEEE-754 float into the hash state, normalizing -0.0 to +0.0.
  let clean = if value == T(0): T(0) else: value
  when sizeof(T) == 4:
    mixBytes(h.state, uint64(cast[uint32](clean)), 4)
  else:
    mixBytes(h.state, cast[uint64](clean), 8)

func updateFloats*[T: SomeFloat](h: var FpStateHasher; values: openArray[T]) =
  ## Mixes a slice of IEEE-754 floats in order.
  for item in values:
    h.updateFloat(item)

func finish*(h: FpStateHasher): uint64 {.inline.} =
  ## Returns the finalized 64-bit digest.
  h.state
