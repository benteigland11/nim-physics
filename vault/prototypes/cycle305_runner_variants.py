#!/usr/bin/env python3
# Generate instrumented and exact-hashing runner variants in an isolated copy.
import sys, subprocess, json, os
sys.dont_write_bytecode = True
from pathlib import Path

BASE = Path('/workspace/nim-physics-s77probe')
REPO = Path('/workspace/nim-physics')

HASH = r'''
import std/dynlib

type
  FastDigest = proc(data: pointer; count: csize_t; md: pointer; size: ptr cuint;
                    typ: pointer; engine: pointer): cint {.cdecl, gcsafe.}
  FastSha = proc(): pointer {.cdecl, gcsafe.}

var fastDigest: FastDigest
var fastSha: FastSha

proc loadFastHash() =
  when defined(linux):
    let h = loadLib("libcrypto.so.3")
    if h != nil:
      let a = symAddr(h, "EVP_Digest")
      let b = symAddr(h, "EVP_sha256")
      if a != nil and b != nil:
        fastDigest = cast[FastDigest](a)
        fastSha = cast[FastSha](b)
loadFastHash()

proc fastSha256Hex*(data: string): string {.noSideEffect.} =
  {.cast(noSideEffect).}:
    if data.len >= 256 and fastDigest != nil:
      var md: array[32, uint8]
      var size: cuint
      let ok = fastDigest(unsafeAddr data[0], csize_t(data.len), addr md[0], addr size,
                          fastSha(), nil)
      if ok == 1 and size == 32:
        const digits = "0123456789abcdef"
        result = newString(64)
        for i in 0 ..< 32:
          result[2*i] = digits[int(md[i] shr 4)]
          result[2*i+1] = digits[int(md[i] and 15)]
        return
    referenceSha256Hex(data)

'''

FAST_STREAM = r'''proc streamHash(path: string): tuple[hash: string, size: int] =
  let start = getMonoTime()
  var f = open(path, fmRead)
  try:
    var buf {.global.}: string
    # Every call reads the current file content in bounded chunks.
    var state = initSha256()
    var content = ""
    var chunk: array[65536, char]
    while true:
      let n = f.readBuffer(addr chunk[0], chunk.len)
      if n <= 0: break
      let old = content.len
      content.setLen(old + n)
      copyMem(addr content[old], addr chunk[0], n)
      if n < chunk.len: break
    result.size = content.len
    result.hash = fastSha256Hex(content)
  finally:
    f.close()
    addHashTime(start)

'''

# Use independent EVP contexts, so worker threads and nested hashes do not share state.
STREAM = r'''
type
  CNew = proc(): pointer {.cdecl, gcsafe.}
  CInit = proc(ctx, typ, eng: pointer): cint {.cdecl, gcsafe.}
  CUpdate = proc(ctx, data: pointer; n: csize_t): cint {.cdecl, gcsafe.}
  CFinal = proc(ctx, md: pointer; size: ptr cuint): cint {.cdecl, gcsafe.}
  CFree = proc(ctx: pointer) {.cdecl, gcsafe.}

var evpNew: CNew
var evpInit: CInit
var evpUpdate: CUpdate
var evpFinal: CFinal
var evpFree: CFree
proc loadEvp() =
  let h = loadLib("libcrypto.so.3")
  if h != nil:
    evpNew = cast[CNew](symAddr(h,"EVP_MD_CTX_new"))
    evpInit = cast[CInit](symAddr(h,"EVP_DigestInit_ex"))
    evpUpdate = cast[CUpdate](symAddr(h,"EVP_DigestUpdate"))
    evpFinal = cast[CFinal](symAddr(h,"EVP_DigestFinal_ex"))
    evpFree = cast[CFree](symAddr(h,"EVP_MD_CTX_free"))
loadEvp()

'''

FAST_STREAM = r'''proc streamHash(path: string): tuple[hash: string, size: int] =
  let start = getMonoTime()
  var f = open(path, fmRead)
  var ctx: pointer = nil
  try:
    var buf: array[16384, char]
    var small = ""
    var useFast = false
    if fastSha != nil and evpNew != nil and evpInit != nil and evpUpdate != nil and
       evpFinal != nil and evpFree != nil:
      useFast = true
    var state = initSha256()
    while true:
      let n = f.readBuffer(addr buf[0], buf.len)
      if n <= 0: break
      result.size += n
      if useFast:
        if ctx == nil:
          # Small files are collected and hashed in one call.
          if small.len + n < 256:
            for i in 0 ..< n: small.add buf[i]
            if n < buf.len: break
            continue
          ctx = evpNew()
          if ctx == nil or evpInit(ctx, fastSha(), nil) != 1:
            raise newException(IOError, "SHA-256 initialization failed")
          if small.len > 0:
            if evpUpdate(ctx, unsafeAddr small[0], csize_t(small.len)) != 1:
              raise newException(IOError, "SHA-256 update failed")
        if evpUpdate(ctx, addr buf[0], csize_t(n)) != 1:
          raise newException(IOError, "SHA-256 update failed")
      else:
        var s = newString(n)
        copyMem(addr s[0], addr buf[0], n)
        state.updateSha256(s)
      if n < buf.len: break
    if ctx != nil:
      var md: array[32, uint8]
      var size: cuint
      if evpFinal(ctx, addr md[0], addr size) != 1 or size != 32:
        raise newException(IOError, "SHA-256 finalization failed")
      const digits = "0123456789abcdef"
      result.hash = newString(64)
      for i in 0 ..< 32:
        result.hash[2*i] = digits[int(md[i] shr 4)]
        result.hash[2*i+1] = digits[int(md[i] and 15)]
    elif useFast:
      result.hash = fastSha256Hex(small)
    else:
      result.hash = state.finishSha256()
  finally:
    if ctx != nil: evpFree(ctx)
    f.close()
    addHashTime(start)

'''

TRACE = r'''
import std/json
var c305Lock: Lock
initLock(c305Lock)
var c305Counts = initTable[string, int]()
var c305Times = initTable[string, float]()

proc c305Add(name: string; start: MonoTime) {.gcsafe.} =
  let s = float(inNanoseconds(getMonoTime()-start))/1e9
  {.cast(gcsafe).}:
    acquire(c305Lock)
    c305Counts[name] = c305Counts.getOrDefault(name) + 1
    c305Times[name] = c305Times.getOrDefault(name) + s
    release(c305Lock)

proc c305Write() {.noconv.} =
  let p = getEnv("C305_TRACE")
  if p.len > 0:
    try:
      var j = newJObject()
      for k,v in c305Times:
        j[k] = %*{"seconds": v, "calls": c305Counts[k]}
      var f = open(p, fmAppend)
      f.writeLine($j)
      f.close()
    except CatchableError: discard
addQuitProc(c305Write)

template c305Time(name: string; body: untyped): untyped =
  block:
    let c305Start = getMonoTime()
    defer: c305Add(name, c305Start)
    body

'''

SIMPLE_STREAM='proc streamHash(path: string): tuple[hash: string, size: int] =\n  let start = getMonoTime()\n  try:\n    let content = readFile(path)\n    result.size = content.len\n    result.hash = sha256Hex(content)\n  finally:\n    addHashTime(start)\n\n'

def original(path):
    return subprocess.check_output(['git','-C',str(REPO),'show','HEAD:'+path],text=True)

def replace_once(s,a,b):
    assert s.count(a)==1,(a,s.count(a))
    return s.replace(a,b)

def make(variant):
    import re
    s=original('tools/run_tests.nim')
    w=original('cg/universal_parallel_test_runner_nim/src/parallel_test_shards.nim')
    if variant=='fast':
        original_hash=chr(10).join([
          'func sha256Hex*(data: string): string =',
          '  ## FIPS 180-4 SHA-256 as 64 lowercase hexadecimal characters.',
          '  var s = initSha256()',
          '  shaUpdate(s, data)',
          '  shaFinish(s)'])
        changed=original_hash.replace('func sha256Hex*', 'func referenceSha256Hex*')
        w=replace_once(w,original_hash,changed+chr(10)+HASH+
          'proc sha256Hex*(data: string): string {.noSideEffect.} = fastSha256Hex(data)'+chr(10))
        a=s.index('proc streamHash(')
        b=s.index('proc smallHash(')
        s=s[:a]+SIMPLE_STREAM+s[b:]
    if variant=='trace':
        s=replace_once(s,'proc computeSourceKey(',TRACE+'proc computeSourceKey(')
        funcs=[
          ('detectToolchain','}): Toolchain =','()'),
        ]
        # Wrap selected functions by renaming the implementation and inserting a wrapper.
        defs=[
          ('detectToolchain','296: placeholder')]
        specs=[
          ('detectToolchain','proc detectToolchain(): Toolchain =','','',False),
          ('streamHash','proc streamHash(path: string): tuple[hash: string, size: int] =','path','tuple[hash: string, size: int]',False),
          ('dependencyIdentity','proc dependencyIdentity(path: string): string =','path','string',False),
          ('computeSourceKey','proc computeSourceKey(testsDir, srcPath: string): string =','testsDir, srcPath','string',False),
          ('lookupBinary','proc lookupBinary(f: FileState): Lookup =','f','Lookup',False),
          ('freshProblem','proc freshProblem(f: FileState; dependencies: seq[string]): string =','f, dependencies','string',False),
          ('takeSnapshot','''proc takeSnapshot(testsDir, srcPath: string; tc: Toolchain; previous: seq[string] = @[];
                  full = true; selected: seq[string] = @[]): BinarySnapshot =''','testsDir, srcPath, tc, previous, full, selected','BinarySnapshot',False),
        ]
        for name,sig,args,ret,_ in specs:
            new=sig.replace('proc '+name+'(','proc c305_'+name+'(',1)
            s=replace_once(s,sig,new)
        # Insert wrappers immediately before functions that follow each implementation.
        anchors={
          'detectToolchain':'proc commonConfigs(',
          'streamHash':'proc smallHash(',
          'dependencyIdentity':'proc presentIdentity(',
          'computeSourceKey':'proc addSystemConfigs(',
          'lookupBinary':'proc dropMetadata(',
          'freshProblem': chr(10).join(['when defined(posix):', '  proc cFlock(']),
          'takeSnapshot':'proc isStdlib(',
        }
        for name,sig,args,ret,_ in specs:
            wrapper=[sig, '  c305Time("'+name+'"): c305_'+name+'('+args+')', '', anchors[name]]
            s=replace_once(s,anchors[name],chr(10).join(wrapper))
    p=BASE/'proj'
    (p/'tools/run_tests.nim').write_text(s)
    (p/'cg/universal_parallel_test_runner_nim/src/parallel_test_shards.nim').write_text(w)

if __name__=='__main__':
    make(sys.argv[1])
