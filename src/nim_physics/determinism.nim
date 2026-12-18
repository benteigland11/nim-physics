## Deterministic state hashing utilities for bitwise verification and replay checks.
##
## Uses canonical 64-bit FNV-1a over normalized IEEE-754 bit patterns:
## - `-0.0` is normalized to `+0.0` before hashing so signed-zero differences
##   never cause spurious hash mismatches.
## - Avoids platform-dependent `std/hashes`.

import ./math/[vec3, quat]

const
  FnvOffsetBasis64* = 0xcbf29ce484222325'u64
  FnvPrime64* = 0x100000001b3'u64

type
  StateHasher* = object
    h: uint64

func initStateHasher*(): StateHasher {.inline.} =
  ## Initializes a canonical 64-bit FNV-1a state hasher.
  StateHasher(h: FnvOffsetBasis64)

func mixBytes(h: var uint64; bits: uint64; nBytes: static[int]) {.inline.} =
  var v = bits
  for _ in 0 ..< nBytes:
    h = h xor (v and 0xff'u64)
    h = h * FnvPrime64
    v = v shr 8

func updateUint64*(s: var StateHasher; v: uint64) {.inline.} =
  mixBytes(s.h, v, 8)

func update*[T: SomeFloat](s: var StateHasher; v: T) {.inline.} =
  ## Hashes an IEEE-754 float with `-0.0` normalized to `+0.0`.
  let clean = if v == T(0): T(0) else: v
  when sizeof(T) == 4:
    let bits = cast[uint32](clean)
    mixBytes(s.h, uint64(bits), 4)
  else:
    let bits = cast[uint64](clean)
    mixBytes(s.h, bits, 8)

func update*[T: SomeFloat](s: var StateHasher; v: Vec3[T]) {.inline.} =
  s.update(v.x)
  s.update(v.y)
  s.update(v.z)

func update*[T: SomeFloat](s: var StateHasher; q: Quat[T]) {.inline.} =
  s.update(q.x)
  s.update(q.y)
  s.update(q.z)
  s.update(q.w)

func finish*(s: StateHasher): uint64 {.inline.} =
  ## Returns the finalized 64-bit state hash.
  s.h
