#!/usr/bin/env python3
# Passive CPU sampler for Cycle 273 test processes; does not start test binaries.
import sys, os, time, ctypes, mmap, struct, collections, json, bisect, signal
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parent))
import cycle273_walltime_probe as p

parent=int(sys.argv[1])
deadline=float(sys.argv[2])
state={}
stop=False
def done(*_):
 global stop
 stop=True
signal.signal(signal.SIGTERM,done)

def drain(s):
 for tid,(fd,mm) in s["fds"].items():
  head=struct.unpack_from("<Q",mm,1024)[0]
  tail=struct.unpack_from("<Q",mm,1032)[0]
  size=len(mm)-4096
  while tail<head:
   def get(off,n):
    st=off%size
    if st+n<=size:return mm[4096+st:4096+st+n]
    return mm[4096+st:4096+size]+mm[4096:4096+st+n-size]
   typ,misc,sz=struct.unpack("<IHH",get(tail,8))
   if sz<8:break
   if typ==9 and sz>=16:
    ip=struct.unpack("<Q",get(tail+8,8))[0]
    m=next((m for m in s["maps"] if m[0]<=ip<m[1]),None)
    if m and m[4]==s["binary"]:
     i=bisect.bisect_right(s["addr"],ip-s["base"])-1
     name=s["names"][i] if i>=0 else "unknown"
    else:name="external:"+(os.path.basename(m[4]) if m else "unknown")
    s["samples"][name]+=1
   tail+=sz
  struct.pack_into("<Q",mm,1032,tail)

def save(s):
 total=sum(s["samples"].values())
 p.save(p.OUT/("profile_"+Path(s["binary"]).parent.parent.name+"_"+Path(s["binary"]).name+".json"),
  {"binary":s["binary"],"samples":total,"threads":len(s["fds"]),"started":s["started"],
   "ended":time.time(),"error":s["error"],"functions":s["samples"].most_common()})

last_save=time.time()
while (Path(f"/proc/{parent}").exists() and not stop and time.time()<deadline):
 for pid_s in os.listdir("/proc"):
  if not pid_s.isdigit():continue
  try:
   pid=int(pid_s)
   stat=Path(f"/proc/{pid}/stat").read_text()
   ppid=int(stat.rsplit(")",1)[1].split()[1])
   if ppid!=parent:continue
   exe=os.readlink(f"/proc/{pid}/exe")
   if not exe.startswith(str(p.OUT)+"/"):continue
   if pid not in state:
    addr,names=p.symbols(exe)
    state[pid]={"binary":exe,"fds":{},"maps":[],"addr":addr,"names":names,
                "samples":collections.Counter(),"started":time.time(),"error":None}
   s=state[pid]
   maps=[]
   for ml in Path(f"/proc/{pid}/maps").read_text().splitlines():
    parts=ml.split(None,5)
    lo,hi=[int(x,16) for x in parts[0].split("-")]
    maps.append((lo,hi,int(parts[2],16),parts[1],parts[5] if len(parts)>5 else ""))
   s["maps"]=maps
   bm=[m for m in maps if m[4]==exe]
   s["base"]=min((m[0]-m[2] for m in bm),default=0)
   with open(exe,"rb") as f:hdr=f.read(18)
   if struct.unpack_from("<H",hdr,16)[0]!=3:s["base"]=0
   for tid_s in os.listdir(f"/proc/{pid}/task"):
    tid=int(tid_s)
    if tid in s["fds"]:continue
    attr=p.Attr()
    attr.type=1;attr.size=ctypes.sizeof(p.Attr);attr.config=0
    attr.sample_freq=99;attr.sample_type=1
    attr.flags=(1<<5)|(1<<6)|(1<<10);attr.wakeup_events=1
    fd=p.libc.syscall(298,ctypes.byref(attr),tid,-1,-1,0)
    if fd<0:
      s["error"]="perf_event_open errno "+str(ctypes.get_errno());continue
    try:mm=mmap.mmap(fd,4096*17)
    except Exception as e:
      os.close(fd);s["error"]=str(e);continue
    s["fds"][tid]=(fd,mm)
   drain(s)
  except (FileNotFoundError,ProcessLookupError,PermissionError):pass
 for pid in list(state):
  if not Path(f"/proc/{pid}").exists():
   s=state.pop(pid);drain(s);save(s)
   for fd,mm in s["fds"].values():mm.close();os.close(fd)
 if time.time()-last_save>10:
  for s in state.values():save(s)
  last_save=time.time()
 time.sleep(.2)
for s in state.values():
 drain(s);save(s)
