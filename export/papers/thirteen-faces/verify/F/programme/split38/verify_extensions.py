"""Additional attachment certificates for the 3+8 split."""
from pathlib import Path
import runpy
import json

v = runpy.run_path(str(Path(__file__).with_name("verify.py")))
core, A, TARGET, T, P, CUT, check, ceil, split = (
    v[name] for name in 'core A TARGET T P CUT check ceil split'.split()
)
LOWER = ceil(785*A,1000)


def replay(i, attach):
    check(attach in (2,9))
    mode = 1 if attach==2 else 2
    offset = 2 if attach==2 else 3
    target = LOWER if attach==2 else TARGET
    if i>=4 and attach==9:
        return v['replay'](i)
    path = Path(__file__).with_name(f'stream-{i}-{attach}.json')
    stream = json.loads(path.read_text(), parse_float=core['bad'], parse_constant=core['bad'])
    check(type(stream) is list)
    D = [3]+[0]*(i-1)+[8-i]
    args = i, CUT, D, mode
    stack = [((0,2*P),(T//3,T))]
    counts = [0]*4
    for tag in stream:
        check(stack,'trailing',i,tag)
        rect = stack.pop()
        box = rect[0]+rect[1]
        if type(tag) is list:
            check(len(tag)==3 and all(type(x) is int for x in tag),tag)
            check(core['test'](*args,box,tag) is not None,i,box,tag)
            counts[3]+=1
            continue
        check(type(tag) is int and tag in (-1,0,1,2),tag)
        if tag==-1:
            stack.extend(split(rect,(T,P)))
        elif tag==0:
            check(core['test'](*args,box,0)==0,i,box)
            counts[0]+=1
        else:
            check(i in (2,3))
            info = v['long_prepare'](i,box,False,target)
            check(info is None or info and (
                v['long_pass'](info) if tag==1 else v['conditional'](info,offset)
            ),i,box,tag)
            counts[tag]+=1
    check(not stack,'incomplete',i)
    return counts


def main():
    ids = v['check_ids']()
    for attach in (2,9):
        q = LOWER if attach==2 else TARGET
        leaves = v['short_proof'](q,attach!=2)
        print('Attachment', attach, 'short target', q, 'leaves', leaves, flush=True)
        for i in (5,4,3,2):
            counts = replay(i,attach)
            print('crossing',i,'leaves',sum(counts),'algebra, plain, conditioned, legacy',counts,flush=True)
        print('Excluded F13',ids[attach],flush=True)


if __name__=='__main__':
    try:
        main()
    except (KeyError,IndexError,TypeError,ValueError,OSError,RecursionError) as exc:
        raise ArithmeticError('invalid extension certificate') from exc
