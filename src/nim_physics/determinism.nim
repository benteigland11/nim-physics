## Deterministic state hashing utilities for bitwise verification and replay checks.
##
## Thin wrapper over Cartograph widget `cg/universal_fp_state_hash_nim`:
## - Uses canonical 64-bit FNV-1a over normalized IEEE-754 bit patterns.
## - `-0.0` is normalized to `+0.0` before hashing so signed-zero differences
##   never cause spurious hash mismatches.
## - Adds `Vec3[T]` and `Quat[T]` overloads for physics engine state hashing.

import ./math/[vec3, quat]
import cg/universal_fp_state_hash_nim/src/fp_state_hash_lib

export FnvOffsetBasis64, FnvPrime64, updateUint64, finish

type
  StateHasher* = FpStateHasher

func initStateHasher*(): StateHasher {.inline.} =
  ## Initializes a canonical 64-bit FNV-1a state hasher.
  initFpStateHasher()

func update*[T: SomeFloat](s: var StateHasher; v: T) {.inline.} =
  ## Hashes an IEEE-754 float with `-0.0` normalized to `+0.0`.
  s.updateFloat(v)

func update*[T: SomeFloat](s: var StateHasher; v: Vec3[T]) {.inline.} =
  s.update(v.x)
  s.update(v.y)
  s.update(v.z)

func update*[T: SomeFloat](s: var StateHasher; q: Quat[T]) {.inline.} =
  s.update(q.x)
  s.update(q.y)
  s.update(q.z)
  s.update(q.w)
