## Optional OpenSSL 3 loader. The reusable runner widget receives these
## callbacks and otherwise uses its pure-Nim implementation.
import cg/universal_parallel_test_runner_nim/src/parallel_test_runner_lib

const acceleratedPlatform = not defined(cgPureSha256) and (defined(linux) or defined(macosx))
when acceleratedPlatform:
  import std/dynlib

var backendLoaded = false

proc loadOptionalSha256*() =
  if backendLoaded: return
  backendLoaded = true
  when acceleratedPlatform:
    var candidates: seq[string]
    when defined(linux):
      candidates = @["libcrypto.so.3"]
    else:
      candidates = @["/opt/homebrew/opt/openssl@3/lib/libcrypto.3.dylib",
                     "/usr/local/opt/openssl@3/lib/libcrypto.3.dylib"]
    for name in candidates:
      let h = loadLib(name)
      if h == nil: continue
      let pNew = symAddr(h, "EVP_MD_CTX_new")
      let pFree = symAddr(h, "EVP_MD_CTX_free")
      let pMd = symAddr(h, "EVP_sha256")
      let pInit = symAddr(h, "EVP_DigestInit_ex")
      let pUpdate = symAddr(h, "EVP_DigestUpdate")
      let pFinal = symAddr(h, "EVP_DigestFinal_ex")
      if pNew == nil or pFree == nil or pMd == nil or pInit == nil or
         pUpdate == nil or pFinal == nil:
        continue
      var lib: Sha256Backend
      lib.newCtx = cast[NewFn](pNew)
      lib.freeCtx = cast[FreeFn](pFree)
      lib.md = cast[MdFn](pMd)()
      lib.init = cast[InitFn](pInit)
      lib.update = cast[UpdateFn](pUpdate)
      lib.final = cast[FinalFn](pFinal)
      if lib.md == nil: continue
      registerSha256Backend(lib)
      break

loadOptionalSha256()
