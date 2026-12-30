#!/usr/bin/env python3
# Nested-runner measurements in /workspace/nim-physics-s77probe.
import sys, os, time, subprocess, json, shutil, resource, collections
sys.dont_write_bytecode=True
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from cycle305_probe import BASE, PROJ, OUT, record, compile_test
import cycle305_runner_variants as variants

def timed(cmd,cwd=PROJ,env=None,timeout=300):
    t=time.monotonic()
    p=subprocess.Popen(list(map(str,cmd)),cwd=cwd,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    data=p.stdout.read()
    _,st,u=os.wait4(p.pid,0)
    p.returncode=os.waitstatus_to_exitcode(st)
    p.stdout.close()
    return dict(wall=round(time.monotonic()-t,4),cpu=round(u.ru_utime+u.ru_stime,4),exit=p.returncode),data

def env_for(**kw):
    e=dict(os.environ)
    for k in ['NIM_PHYSICS_TEST_ARGS','NIM_PHYSICS_TEST_JOBS','C305_TRACE']:
        e.pop(k,None)
    e.update(kw)
    return e

def build():
    for v in (sys.argv[2:] or ['base','fast','trace']):
        variants.make(v)
        d=BASE/('runner_'+v)
        d.mkdir(exist_ok=True)
        # Independent copy of the recorded runner cache accelerates preparation.
        src=Path('/workspace/nim-physics/build/nimcache/_runner')
        if not (d/'cache').exists(): shutil.copytree(src,d/'cache')
        for phase in ['initial','warm']:
            cmd=['/home/box/.local/nim/bin/nim','c','-d:release','--hints:off','--warnings:off',
                 '--path:'+str(PROJ),'--parallelBuild:1','--nimcache:'+str(d/'cache'),
                 '-o:'+str(d/'run_tests'),str(PROJ/'tools/run_tests.nim')]
            r,data=timed(cmd)
            r.update(variant=v,phase='build_'+phase,command=cmd)
            record('runner',r)
            if r['exit']:
                print(data.decode(errors='replace')[-6000:])
                variants.make('base')
                raise SystemExit(1)
        if v in ('base',):
            cold=BASE/'runner_cold'
            cold.mkdir(exist_ok=True)
            cmd=[x.replace(str(d),str(cold)) for x in cmd]
            r,data=timed(cmd)
            r.update(variant=v,phase='build_cold',command=cmd)
            record('runner',r)
            if r['exit']: print(data.decode(errors='replace')[-3000:]); raise SystemExit(1)
    variants.make('base')

def fixture(name,large=False):
    d=BASE/name
    shutil.rmtree(d,ignore_errors=True)
    for sub in ['tests','src','tools','cg']: (d/sub).mkdir(parents=True)
    shutil.copy2(PROJ/'config.nims',d/'config.nims')
    if large:
        for sub in ['src','cg']:
            shutil.rmtree(d/sub)
            shutil.copytree(PROJ/sub,d/sub,symlinks=True)
    if (d/'src/cg').is_symlink(): (d/'src/cg').unlink()
    if large and not (d/'src/cg').exists(): os.symlink(d/'cg',d/'src/cg')
    (d/'src/c305_value.nim').write_text('const fixtureValue* = "value-A"'+chr(10))
    (d/'tests/test_c305.nim').write_text(chr(10).join([
       'import c305_value','import std/unittest','suite "fixture":',
       '  test "value":','    echo fixtureValue','    check true','']))
    return d

def invoke(v,d,label,extra=(),trace=False):
    tf=BASE/'trace.jsonl'
    if trace and tf.exists(): tf.unlink()
    e=env_for(**({'C305_TRACE':str(tf)} if trace else {}))
    cmd=[str(BASE/('runner_'+v)/'run_tests'),'-j:2','--tests-dir:'+str(d/'tests'),
         '--build-dir:'+str(d/'build'),'--src-path:'+str(d/'src'),*extra]
    r,data=timed(cmd,cwd=d,env=e)
    sp=d/'build/test_runs/current/summary.json'
    summary=json.loads(sp.read_text()) if sp.exists() else {}
    bc=d/'build/test_runs/current/binary_cache.tsv'
    log=d/'build/test_runs/current/test_c305.run.log'
    r.update(variant=v,label=label,fixture=d.name,command=cmd,
       summary={k:summary.get(k) for k in ['compile_s','run_s','hashing_s','compiled_files','binary_reused_files','ok','failures']},
       decision=(bc.read_text().splitlines()[1].split(chr(9))[1] if bc.exists() and len(bc.read_text().splitlines())>1 else None),
       test_output=log.read_text() if log.exists() else None)
    mp=d/'build/tests/test_c305.build.json'
    if mp.exists():
        m=json.loads(mp.read_text())
        r['compile_key']=m.get('compile_key')
    if trace and tf.exists():
        r['trace']=[json.loads(l) for l in tf.read_text().splitlines()]
    record('runner',{k:val for k,val in r.items() if k!='test_output'} | {'test_output':r['test_output']})
    if r['exit'] and label not in ['intentional']:
        print(data.decode(errors='replace')[-2000:],flush=True)
    return r

def measure():
    for _ in range(5):
        r,_=timed([BASE/'runner_base/run_tests','--help'],env=env_for())
        r.update(label='startup_help')
        record('runner',r)
    for name,large in [('fixture_small',False),('fixture_enginecopy',True)]:
        d=fixture(name+'_trace',large)
        invoke('trace',d,'trace_cold',trace=True)
        invoke('trace',d,'trace_hit',trace=True)
        invoke('trace',d,'trace_rebuild',['--rebuild'],trace=True)

def pairs():
    checks=[]
    for name,large,rounds in [('small',False,5),('large',True,3)]:
        ds={v:fixture('pair_'+name,False) for v in []}
        # Use the same directory for both variants so recorded keys are directly comparable.
        d=fixture('pair_'+name,large)
        for v in ['base']:
            invoke(v,d,'prepare_'+name)
        initial=BASE/('pair_saved_'+name)
        shutil.rmtree(initial,ignore_errors=True)
        shutil.copytree(d,initial,symlinks=True)
        for i in range(rounds):
            order=['base','fast'] if i%2==0 else ['fast','base']
            for mode in ['hit','change']:
                for v in order:
                    shutil.rmtree(d)
                    shutil.copytree(initial,d,symlinks=True)
                    if mode=='change':
                        p=d/'src/c305_value.nim'
                        st=p.stat()
                        p.write_text('const fixtureValue* = "value-B"'+chr(10))
                        os.utime(p,ns=(st.st_atime_ns,st.st_mtime_ns))
                    r=invoke(v,d,'pair_'+name+'_'+mode)
                    checks.append((name,mode,i,v,r['exit'],r['decision'],r['compile_key'] if hasattr(r,'x') else r.get('compile_key'),r['test_output']))
    (OUT/'runner_pair_checks.json').write_text(json.dumps(checks,indent=2))

if __name__=='__main__':
    {'build':build,'measure':measure,'pairs':pairs}[sys.argv[1]]()
