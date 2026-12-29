import os, subprocess, time, json, hashlib, glob, shutil
from pathlib import Path

ROOT=Path('/tmp/c281_probe')
PROJ=ROOT/'proj'
REPO=Path('/workspace/nim-physics')
OUT=REPO/'vault/prototypes/cycle281_logs'
OUT.mkdir(exist_ok=True)
ENV=dict(os.environ)
ENV['PATH']='/home/box/.nimble/bin:/home/box/bin:/home/box/.local/bin:'+ENV['PATH']
ENV['PYTHONDONTWRITEBYTECODE']='1'

def rec(group, **x):
    x['load1']=round(os.getloadavg()[0],2)
    with open(OUT/(group+'.jsonl'),'a') as f:
        f.write(json.dumps(x)+'\n')
    return x

def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def run(cmd,cwd=PROJ,env=None,timeout=600):
    t=time.monotonic()
    p=subprocess.Popen(['nice','-n','10',*map(str,cmd)],cwd=cwd,env=env or ENV,
                       stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    import threading
    chunks=[]
    def reader():
        chunks.append(p.stdout.read())
    th=threading.Thread(target=reader);th.start()
    timed=[False]
    def kill():
        timed[0]=True
        try: p.kill()
        except ProcessLookupError: pass
    timer=threading.Timer(timeout,kill);timer.start()
    _,status,u=os.wait4(p.pid,0)
    timer.cancel()
    p.returncode=os.waitstatus_to_exitcode(status)
    th.join();p.stdout.close()
    return dict(seconds=round(time.monotonic()-t,4),user=round(u.ru_utime,3),
                sys=round(u.ru_stime,3),maxrss_kb=u.ru_maxrss,code=p.returncode,
                timeout=timed[0]),b''.join(chunks)

def compile_cmd(test, tag=None, extra=()):
    tag=tag or test
    return ['nim','c','--hints:off','--path:src','--parallelBuild:1',
            '--nimcache:'+str(ROOT/('cache_'+tag)),'-o:'+str(ROOT/(tag+'.bin')),
            *extra,'tests/'+test+'.nim']

def snapshot(tag):
    d={}
    for p in (ROOT/('cache_'+tag)).glob('*'):
        if p.name.endswith(('.c','.o','.h')) and p.is_file():
            s=p.stat(); d[p.name]=(s.st_mtime_ns,s.st_size)
    return d
