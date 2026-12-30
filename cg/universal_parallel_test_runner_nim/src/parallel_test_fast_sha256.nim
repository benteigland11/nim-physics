## Optional accelerated SHA-256. OpenSSL 3 is loaded dynamically; existing
## pure-Nim SHA-256 remains the reference and the fallback.
import std/locks
import parallel_test_shards

type
  NewFn* = proc (): pointer {.cdecl, gcsafe, raises: [].}
  FreeFn* = proc (ctx: pointer) {.cdecl, gcsafe, raises: [].}
  MdFn* = proc (): pointer {.cdecl, gcsafe, raises: [].}
  InitFn* = proc (ctx, md, engine: pointer): cint {.cdecl, gcsafe, raises: [].}
  UpdateFn* = proc (ctx, data: pointer; len: csize_t): cint {.cdecl, gcsafe, raises: [].}
  FinalFn* = proc (ctx: pointer; md: ptr uint8; len: ptr cuint): cint {.cdecl, gcsafe, raises: [].}
  Sha256Backend* = object
    newCtx*: NewFn
    freeCtx*: FreeFn
    md*: pointer
    init*: InitFn
    update*: UpdateFn
    final*: FinalFn
  Library = object
    loaded: bool
    newCtx: NewFn
    freeCtx: FreeFn
    md: pointer
    init: InitFn
    update: UpdateFn
    final: FinalFn

  Resource = object
    ctx: pointer

  FastSha256Obj = object
    resource: Resource
    pure: Sha256State
    accelerated: bool
    finished: bool
    failed: bool
    scratch: string
  FastSha256* = ref FastSha256Obj ## private fields; one independent context per stream

var
  library: Library
  initLock: Lock
  initialized: bool

proc release(r: var Resource) {.raises: [].} =
  if r.ctx != nil:
    let c = r.ctx
    r.ctx = nil
    {.cast(gcsafe).}:
      library.freeCtx(c)

when defined(gcDestructors):
  proc `=destroy`(r: Resource) =
    if r.ctx != nil:
      {.cast(gcsafe).}:
        library.freeCtx(r.ctx)

  proc `=copy`(a: var Resource; b: Resource) {.error.}

  proc `=sink`(a: var Resource; b: Resource) =
    if a.ctx != b.ctx:
      if a.ctx != nil:
        {.cast(gcsafe).}:
          library.freeCtx(a.ctx)
      a.ctx = b.ctx

proc initFastSha256*() {.gcsafe.} =
  ## Initializes hashing. Call before starting worker threads.
  acquire(initLock)
  defer: release(initLock)
  initialized = true

proc registerSha256Backend*(backend: Sha256Backend) =
  ## Register an optional accelerator before starting worker threads.
  ## Without registration, hashing uses the pure-Nim reference.
  when not defined(cgPureSha256):
    if backend.newCtx == nil or backend.freeCtx == nil or backend.md == nil or
       backend.init == nil or backend.update == nil or backend.final == nil:
      raise newException(ValueError, "SHA-256 accelerator: incomplete backend")
    acquire(initLock)
    defer: release(initLock)
    if library.loaded:
      raise newException(ValueError, "SHA-256 accelerator: backend already registered")
    library = Library(loaded: true, newCtx: backend.newCtx, freeCtx: backend.freeCtx,
      md: backend.md, init: backend.init, update: backend.update, final: backend.final)
    initialized = true

proc sha256Backend*(): string =
  initFastSha256()
  {.cast(gcsafe).}:
    if library.loaded: "openssl" else: "pure"

proc hex(bytes: array[64, uint8]; n: int): string =
  const digits = "0123456789abcdef"
  result = newString(n * 2)
  for i in 0 ..< n:
    result[2*i] = digits[int(bytes[i] shr 4)]
    result[2*i+1] = digits[int(bytes[i] and 15)]

proc finalizeRef(s: FastSha256) =
  if s != nil:
    release(s.resource)

proc newFastSha256*(forcePure = false): FastSha256 =
  initFastSha256()
  result = FastSha256(pure: initSha256())
  when not defined(gcDestructors):
    GC_addFinalizer(result, finalizeRef)
  if not forcePure:
    {.cast(gcsafe).}:
      if library.loaded:
        let c = library.newCtx()
        if c == nil:
          raise newException(IOError, "SHA-256 accelerator: cannot create context")
        result.resource.ctx = c
        if library.init(c, library.md, nil) != 1:
          release(result.resource)
          raise newException(IOError, "SHA-256 accelerator: cannot initialize context")
        result.accelerated = true

proc updateFastSha256*(s: FastSha256; data: pointer; len: int) =
  if s == nil: raise newException(IOError, "SHA-256 stream is nil")
  if s.finished or s.failed:
    raise newException(ValueError, "SHA-256 stream is already finished")
  try:
    if len < 0 or (len > 0 and data == nil):
      raise newException(ValueError, "SHA-256: invalid input buffer")
    if len == 0: return
    if s.accelerated:
      var ok = false
      {.cast(gcsafe).}:
        ok = library.update(s.resource.ctx, data, csize_t(len)) == 1
      if not ok:
        raise newException(IOError, "SHA-256 accelerator update failed")
    else:
      var part: string
      if s.scratch.len < len:
        s.scratch.setLen(len)
      if s.scratch.len > len:
        # Keep the scratch buffer, but pass only the requested bytes.
        copyMem(addr s.scratch[0], data, len)
        var rest = len
        # Hash through the existing reference API without retaining caller memory.
        let saved = move(s.scratch)
        part = saved[0 ..< rest]
        s.scratch = saved
        updateSha256(s.pure, part)
      else:
        copyMem(addr s.scratch[0], data, len)
        updateSha256(s.pure, s.scratch)
  except CatchableError as e:
    s.failed = true
    release(s.resource)
    if e of IOError: raise e
    if s.accelerated:
      raise newException(IOError, "SHA-256 accelerator update failed: " & e.msg)
    raise e

proc finishFastSha256*(s: FastSha256): string =
  if s == nil: raise newException(IOError, "SHA-256 stream is nil")
  if s.finished or s.failed:
    raise newException(ValueError, "SHA-256 stream is already finished")
  s.finished = true
  s.scratch.setLen(0)
  if s.accelerated:
    var bytes: array[64, uint8]
    var n: cuint = 0
    var ok = false
    try:
      {.cast(gcsafe).}:
        ok = library.final(s.resource.ctx, addr bytes[0], addr n) == 1
    finally:
      release(s.resource)
    if not ok or n != 32:
      s.failed = true
      raise newException(IOError, "SHA-256 accelerator finalization failed")
    result = hex(bytes, 32)
  else:
    result = finishSha256(s.pure)

proc closeFastSha256*(s: FastSha256) =
  ## Abandon a stream and immediately release its native context.
  if s != nil:
    s.finished = true
    release(s.resource)

proc fastSha256Hex*(data: string; forcePure = false): string =
  if forcePure or data.len < 256:
    return sha256Hex(data)
  try:
    let s = newFastSha256()
    try:
      updateFastSha256(s, unsafeAddr data[0], data.len)
      result = finishFastSha256(s)
    finally:
      release(s.resource)
  except CatchableError:
    result = sha256Hex(data)

initLock(initLock)
initFastSha256()
