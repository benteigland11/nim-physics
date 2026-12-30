#!/usr/bin/env python3
# Repeat compiler probes with an edit that regenerates world module code.
import sys, json, collections, re
sys.dont_write_bytecode=True
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from cycle305_compiler import *

target=PROJ/'src/nim_physics/dynamics/world.nim'
original=target.read_text()
modified=original+chr(10)+'var c305CompilerProbe* {.volatile.}: int'+chr(10)+'c305CompilerProbe = 305'+chr(10)

flags={}
try:
 target.write_text(modified)
 for t,vs in [('test_slice22',['noline','O1','base']),
              ('test_slice72_variable_mass_world',['base','O1'])]:
  for v in vs:
   one(t,v,'effective_edit',run=True)
   p=BASE/('cc_'+v+'_'+t)/'cache'/(t+'.json')
   if p.exists():
    j=json.loads(p.read_text())
    c=collections.Counter()
    for src,cmd in j.get('compile',[]):
     opts=re.findall(r'(?:^| )-O[0-9sz](?= |$)',cmd)
     c[' '.join(o.strip() for o in opts)]+=1
    flags[t+'/'+v]=dict(c)
finally:
 target.write_text(original)
(OUT/'compiler_flags.json').write_text(json.dumps(flags,indent=2))
print(json.dumps(flags,indent=2))
