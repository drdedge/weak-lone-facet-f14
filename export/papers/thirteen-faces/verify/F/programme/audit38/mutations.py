"""Exercise rejected streams in memory. Keep the proof inputs unchanged."""
from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
from runpy import run_path

HERE=Path(__file__).resolve().parent
main=run_path(str(HERE/'audit.py'))
local=run_path(str(HERE/'local.py'))

class Data:
    def __init__(self,items):
        self.content=json.dumps(items)
    def __truediv__(self,other):
        return self
    def read_text(self):
        return self.content

def reader(fn,key,*args):
    def check(stream):
        old=fn.__globals__[key]
        fn.__globals__[key]=Data(stream)
        try:
            with redirect_stdout(StringIO()):
                fn(*args)
        finally:
            fn.__globals__[key]=old
    return check

def reject(name,fn,*args):
    try:
        fn(*args)
    except ArithmeticError:
        print("rejected",name)
    else:
        raise ArithmeticError("mutation accepted",name)

def exercise(which,path,fn):
    entries=json.loads(path.read_text())
    fn(entries)
    print("accepted",which)
    reject(which+" missing subtree",fn,entries[:-1])
    reject(which+" trailing split",fn,entries+[-1])
    reject(which+" Boolean",fn,[True])
    reject(which+" float",fn,[0.0])
    reject(which+" bad code",fn,[77])
    reject(which+" false algebraic root",fn,[0])
    reject(which+" oversize probe",fn,[[257,0,0]])
    reject(which+" missing probe field",fn,[[12,0]])
    reject(which+" invalid sharing",fn,[[12,0,3]])

exercise("main",main["DATA"]/"stream-5-1.json",reader(main["verify"],"DATA",5,1))
exercise("T6596",HERE/"twin-5.json",reader(local["full_crossing"],"here",5))
reject("invalid multi-angle range",main["multiple"],4260,7)
reject("unsplittable angular bin",main["halve"],(8,9),0)
reject("T6596 unproved box",local['verify'],(12899,12901,72790000,72810000))
