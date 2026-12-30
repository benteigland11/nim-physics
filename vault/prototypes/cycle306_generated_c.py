import os,csv,collections,hashlib,time,json
os.chdir('/workspace/nim-physics')
t=time.time()
files=sorted(set(r['file'] for r in csv.DictReader(open('vault/prototypes/cycle304_logs/phases.tsv'),delimiter='\t')))
def cfg(f):
 out=''
 for e in ['.nims','.cfg','.nimcfg']:
  p='tests/'+f+e
  if os.path.exists(p): out+=open(p).read()
 return out
seen={}; seenraw={}
total=0; dup=0; count=0; dupcount=0
pair=[]
for f in files:
 d='build/nimcache/'+f
 if not os.path.isdir(d): continue
 jp=d+'/'+f+'.json'
 if not os.path.exists(jp): continue
 j=json.load(open(jp))
 c=cfg(f)
 for obj in j['link']:
  p=obj[:-2]
  if not os.path.isfile(p): continue
  b=open(p,'rb').read()
  h=hashlib.sha256(b).digest()
  n=len(b);total+=n;count+=1
  key=(os.path.basename(p),c,h)
  if key in seen:
   dup+=n;dupcount+=1
  else:seen[key]=f
print(dict(files=count,bytes=total,duplicate_files=dupcount,duplicate_bytes=dup,duplicate_fraction=round(dup/total,4),elapsed=round(time.time()-t,2)))
