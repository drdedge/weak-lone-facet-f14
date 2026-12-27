import subprocess,sys,os,time,concurrent.futures as cf
from pathlib import Path
root=Path('/tmp/r67/research/f13_final'); pins=Path('/tmp/pins/185/research/monostable-9-through-13/programme')
out=Path('/tmp/r67out/j192'); out.mkdir(exist_ok=True)
jobs=[]
for ln in open('/tmp/r67out/cmds192.txt'):
    if ln.startswith('#') or not ln.strip(): continue
    cwd,args,notes=ln.rstrip('\n').split('|')[:3]
    jobs.append((cwd,args,notes))
# dedupe
seen={};
for j in jobs:
    k=(j[0],j[1]); 
    if k in seen: seen[k]=(j[0],j[1],seen[k][2]+','+j[2])
    else: seen[k]=j
jobs=list(seen.values())
only=set(map(int,sys.argv[2:])) if len(sys.argv)>2 else None
N=int(sys.argv[1]) if len(sys.argv)>1 else 2
env={**os.environ,'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1','PATH':'/tmp/r67bin:'+os.environ['PATH']}
def run(i):
    cwd,args,notes=jobs[i]
    a=args.replace('$P',str(pins)).split()
    if cwd=='PIN': d=pins; 
    else: d=(root/cwd) if cwd!='.' else root
    script=d/a[0] if cwd!='PIN' else pins/a[0]
    flags=['-X','utf8','-IBS']
    cmd=['python3.12',*flags,str(script),*a[1:]]
    t=time.time()
    with open(out/f'{i:03}.log','wb') as f:
        r=subprocess.run(cmd,cwd=str(script.parent),stdout=f,stderr=subprocess.STDOUT,env=env)
    el=time.time()-t
    with open('/tmp/r67out/res192.tsv','a') as f: f.write(f'{i}\t{r.returncode}\t{el:.1f}\t{cwd}\t{args}\t{notes}\n')
    return i
ids=sorted(only) if only else range(len(jobs))
if __name__=='__main__':
    with open('/tmp/r67out/jobs192.tsv','w') as f:
        for i,j in enumerate(jobs): f.write(f'{i}\t'+'\t'.join(j)+'\n')
    with cf.ThreadPoolExecutor(N) as ex: list(ex.map(run,ids))
