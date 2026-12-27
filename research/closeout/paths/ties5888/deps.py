import ast,sys,re
from pathlib import Path
root=Path(sys.argv[1]); entries=sys.argv[2:]
dirs=[root,root/'paths',root/'forks',root/'turns',root/'construct']
def find(name,base):
    for d in [base]+dirs:
        p=d/(name+'.py')
        if p.exists(): return p
seen={}; bins=set()
stack=[root/e for e in entries]
while stack:
    p=stack.pop()
    if p in seen: continue
    src=p.read_text(); seen[p]=1
    for m in re.findall(r"['\"]([A-Za-z0-9_]+)['\"]\s*(?:if|\))",src): pass
    for b in re.findall(r"(?:here|HERE|root)\s*/\s*['\"]([A-Za-z0-9_/]+)['\"]",src): bins.add((p.relative_to(root).as_posix(),b))
    t=ast.parse(src)
    for n in ast.walk(t):
        names=[]
        if isinstance(n,ast.Import): names=[a.name for a in n.names]
        elif isinstance(n,ast.ImportFrom) and n.module: names=[n.module]
        for nm in names:
            q=find(nm.split('.')[0],p.parent)
            if q: stack.append(q)
for p in sorted(seen): print('py',p.relative_to(root).as_posix())
for b in sorted(bins): print('ref',*b)
