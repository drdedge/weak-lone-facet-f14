"""Both readers reject damaged partitions and invalid probe menus."""
from pathlib import Path
import json,runpy

here=Path(__file__).resolve().parent
first=runpy.run_path(str(here/'cover.py'))['run']
second=runpy.run_path(str(here/'audit.py'))['replay']
menu,tree=json.loads((here/'range0.json').read_bytes())
bad=[('false root rejection',[menu,'!']),('missing half',[menu,'#!']),
     ('truncated',[menu,tree[:-1]]),('excess',[menu,tree+'!']),
     ('impossible probe',[[[255,0,0,0,0]],'<']),
     ('negative menu index',[menu,'0']),('off end',[menu,chr(60+len(menu))])]
for name,reader in [('primary',first),('independent',second)]:
    for label,record in bad:
        try:
            reader(0,record)
        except ArithmeticError:
            continue
        raise ArithmeticError(name,label)
    print(name,'rejected',len(bad),'damaged records')
