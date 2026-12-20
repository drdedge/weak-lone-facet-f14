"""R11: exhaustive check of the 6+6 assignment / plan / (7,4) transfer bookkeeping.

Model (re-typed from a24main.py:32-66, a26main.py:32-66, a27main.py:32-64, the same code):
  per arm, entries are blocks (mask, j), mask in {0,1}, j in {0,1};
  column '+' uses assignment mask on the arm's local '+' sign, column '-' uses 3-mask;
  bit 1 = own pole 5 assigned to that local sign, bit 2 = own pole 6 assigned to it;
  so own pole 6 is always on the local '-' sign (bit 2 of mask is 0, of 3-mask is 1);
  plan on local '+' = j + (mask>>1) = j, plan on local '-' = (1-j) + ((3-mask)>>1) = 2-j;
  transfer added to (n+, l+, n-, l-) = j*(-7,-4,+7,+4).
The paper's rule (synarms.tex:127-131): on a sign, the trial index is the number of pole-6
rows assigned to it; transfers cancel on each sign.

Claim checked here: for every global assignment of the four assignable rows
(p5 and p6 of arm A, p5 and p6 of arm B, each to global '+' or '-'), each arm has a block and
a local->global sign map (identity or swap) such that
  (i)  the block's assignment of the arm's own p5, p6 equals the global one;
  (ii) the block's j equals the other arm's p6 bit on the arm's local '+' sign;
  (iii) on each global sign both arms use the same plan, equal to the number of p6 rows on it;
  (iv) on each global sign the two arms' transfers sum to zero (componentwise).
Negative controls (each must report failing > 0):
  --control sign : transfer j*(-7,-4,-7,-4) (same sign on both columns, does not cancel);
  --control plan : plan j on both local signs (ignores the own pole-6 row);
  --control own  : NOT a negative control but a second positive form: the paper's literal rule
                   (own p6 bit minus other's, on each sign) with all four masks and no sign swap;
                   it must also report failing = 0, showing the archive's swapped form is the same rule.
usage: python3 -IB r11check.py [--control sign|plan|own]
"""
import sys, itertools

def blocks():
    out = []
    for mask in (0, 1):
        for j in (0, 1):
            plus = mask; minus = 3 - mask
            out.append(dict(mask=mask, j=j,
                            p5={'+': plus & 1, '-': minus & 1},
                            p6={'+': (plus >> 1) & 1, '-': (minus >> 1) & 1},
                            plan={'+': j + (mask >> 1), '-': (1 - j) + ((3 - mask) >> 1)},
                            tr={'+': (-7 * j, -4 * j), '-': (7 * j, 4 * j)}))
    return out

def control_blocks(kind):
    out = []
    for mask in (range(4) if kind == 'own' else (0, 1)):
        for j in (0, 1):
            plus = mask; minus = 3 - mask
            out.append(dict(mask=mask, j=j,
                            p5={'+': plus & 1, '-': minus & 1},
                            p6={'+': (plus >> 1) & 1, '-': (minus >> 1) & 1},
                            plan=({'+': j, '-': j} if kind == 'plan' else
                                  {'+': j + (mask >> 1), '-': (1 - j) + ((3 - mask) >> 1)}),
                            tr=({'+': (-7 * j, -4 * j), '-': (-7 * j, -4 * j)} if kind == 'sign' else
                                {'+': (7 * ((mask >> 1) - j), 4 * ((mask >> 1) - j)),
                                 '-': (-7 * ((mask >> 1) - j), -4 * ((mask >> 1) - j))} if kind == 'own' else
                                {'+': (-7 * j, -4 * j), '-': (7 * j, 4 * j)})))
    return out

def run(B, swaps=(False, True)):
    flip = {'+': '-', '-': '+'}
    bad = 0; total = 0
    for a5, a6, b5, b6 in itertools.product('+-', repeat=4):
        total += 1
        glob = {'A': (a5, a6), 'B': (b5, b6)}
        choices = {}
        for arm, other in (('A', 'B'), ('B', 'A')):
            own5, own6 = glob[arm]; oth6 = glob[other][1]
            opts = []
            for blk in B:
                for swap in swaps:
                    loc2glob = (lambda s: flip[s]) if swap else (lambda s: s)
                    ok = all(blk['p5'][s] == (own5 == loc2glob(s)) for s in '+-') and \
                         all(blk['p6'][s] == (own6 == loc2glob(s)) for s in '+-') and \
                         blk['j'] == (1 if oth6 == loc2glob('+') else 0)
                    if ok:
                        opts.append((blk, loc2glob))
            choices[arm] = opts
        good = False
        for (ba, ma), (bb, mb) in itertools.product(choices['A'], choices['B']):
            fine = True
            for g in '+-':
                la = '+' if ma('+') == g else '-'
                lb = '+' if mb('+') == g else '-'
                npl = (a6 == g) + (b6 == g)
                if not (ba['plan'][la] == bb['plan'][lb] == npl):
                    fine = False
                s = tuple(x + y for x, y in zip(ba['tr'][la], bb['tr'][lb]))
                if s != (0, 0):
                    fine = False
            if fine:
                good = True; break
        if not good:
            bad += 1
            print('FAIL assignment', (a5, a6, b5, b6), 'options', len(choices['A']), len(choices['B']))
    return total, bad

if __name__ == '__main__':
    ctl = sys.argv[sys.argv.index('--control') + 1] if '--control' in sys.argv else None
    B = control_blocks(ctl) if ctl else blocks()
    total, bad = run(B, (False,) if ctl == 'own' else (False, True))
    print('mode', ctl or 'archive-rule', 'assignments', total, 'failing', bad)
    if not ctl:
        for b in B:   # plans in {0,1,2}, summing to 2 over the two signs
            assert b['plan']['+'] + b['plan']['-'] == 2
    if ctl in ('sign', 'plan'):
        sys.exit(0 if bad > 0 else 1)
    sys.exit(0 if bad == 0 else 1)
