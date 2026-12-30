#!/usr/bin/env python3
# Profile copies of the existing recorded binaries; run through publish.sh run-locked.
import sys, shutil
sys.dont_write_bytecode = True
from cycle305_probe import *

for t in sys.argv[1:]:
    tag = 'base_' + t
    d = BASE / tag
    d.mkdir(parents=True, exist_ok=True)
    src = HERE.parent.parent / 'build' / 'tests' / t
    b = d / (t + '.bin')
    shutil.copy2(src, b)
    (OUT / ('binary_' + t + '.sha256')).write_text(hashlib.sha256(b.read_bytes()).hexdigest() + '  ' + t + '\n')
    run_test(t, tag, 'profile_' + t, profile=True, group='profiles')
