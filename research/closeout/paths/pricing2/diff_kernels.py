"""Differential test: the transliterations used by check_lens.py / check_short.py against the
pinned Rust kernels themselves, on synthetic inputs (byte-for-byte equal outputs).

Run from /tmp:  python3 -IBS <this folder>/diff_kernels.py <archive>/research/f13_final <builddir> [cases] [control]

The kernels obtuse_lens.rs, forks/s50.rs, forks/s50five.rs, paths/short3.rs, paths/short3b.rs
and leaf.rs are compiled from the given archive (rustc --edition 2021 -O -C overflow-checks=yes)
into <builddir>.  No Python reader is imported.  This shows that the exact checks test the
code that the receipts were produced with, and not a paraphrase of it.
"""
import sys, json, subprocess, random
from pathlib import Path
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
from exact import T, D, up
import check_lens as CL
import check_short as CS

M, S = CS.M, CS.S


def build(src, out):
    out.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(['rustc', '--edition', '2021', '-O', '-C', 'overflow-checks=yes', str(src), '-o', str(out)],
                   check=True, capture_output=True)
    return out


# ------------------------------------------------------------- full loops (ports)
def charge_tab(lo, hi, qmin, qmax, upper, q, n):
    h = len(lo) - 1
    j = n * h // upper
    t = n * h % upper
    def get(v):
        return v[j] + (0 if t == 0 else up(t * (v[j + 1] - v[j]), upper))
    return up((q - qmin) * get(hi) + (qmax - q) * get(lo), qmax - qmin)


def prefix_loop(kind, cap, i, j, n, budget, tau, wmax, depth):
    if kind == 'obtuse':
        init = (0, T, -T // 2, T // 2)
    else:
        l = n * T // D
        init = ((2 * l * l) // T - l, T, -65 * T // 100, 65 * T // 100) if kind == 4 else (3 * l // 5, T, -T, T)
        depth = min(depth, 18)
    stack = [(*init, 0)]
    count = worst = 0
    while stack:
        z, p, x, q, d = stack.pop()
        count += 1
        if kind == 'obtuse':
            res = CL.box_obtuse(cap, i, j, n, tau, wmax, z, p, x, q)
        else:
            res = CL.box_s50(kind, cap, i, j, n, tau, wmax, z, p, x, q, budget=budget)
        if res['stop'] == 'tail':
            return ('err', [0] * 6)
        if res['stop'] == 'den':
            return ('ok', (0, budget))
        if res['stop'] is not None:
            continue
        x = res['x']
        if kind == 'obtuse':
            q = res['q']
        price = res['price']
        if price < budget:
            worst = max(worst, price)
        elif d >= depth:
            return ('err', [z, p, x, q, res['w'], price - budget])
        elif p - z >= q - x:
            mid = CS.tdiv(p + z, 2)          # Rust '/' truncates; p+z may be negative in s50
            stack.append((mid, p, x, q, d + 1)); stack.append((z, mid, x, q, d + 1))
        else:
            mid = (x + q) // 2
            stack.append((z, p, mid, q, d + 1)); stack.append((z, p, x, mid, d + 1))
    return ('ok', (count, budget - worst))


def region_run(kind, cap, tau, wmax, qmin, qmax, errbase, upper, nmin, lo, hi):
    stack = [(qmin, qmax, nmin, upper, 0)]
    leaves = count = 0
    margin = 1000 * T
    while stack:
        v, w, n, r, d = stack.pop()
        budget = errbase - max(charge_tab(lo, hi, qmin, qmax, upper, v, r), charge_tab(lo, hi, qmin, qmax, upper, w, r))
        tag, val = prefix_loop(kind, cap, v, w, n, budget, tau, wmax, 24)
        lim = (d >= 22) if kind == 'obtuse' else (d >= 15 or leaves > 150)
        if tag == 'ok':
            leaves += 1; count += val[0]; margin = min(margin, val[1])
        elif lim:
            return dict(failure=[v, w, n, r], budget=budget, prefix=val, partial=leaves)
        elif w - v > r - n:
            m = (v + w) // 2
            stack.append((m, w, n, r, d + 1)); stack.append((v, m, n, r, d + 1))
        else:
            m = (n + r) // 2
            stack.append((v, w, m, r, d + 1)); stack.append((v, w, n, m, d + 1))
    return dict(boxes=leaves, ancestors=count, surplus=margin)


def last_argmax(vals):
    best = max(vals)
    return max(k for k, v in enumerate(vals) if v == best)


def short3_solve(t, g, price, goal, limit, rows, refine):
    stack = [([-M] * 4, [M] * 4)]
    count = 0
    best = None
    while stack:
        l, h = stack.pop()
        count += 1
        tr = []
        res = CS.short3_box(rows, (tuple(l), tuple(h)), t, g, price, refine, trimmed=tr)
        l, h = tr
        z = goal + 1 if res is None else res[0]
        if z >= goal:
            best = z if best is None else min(best, z)
            continue
        i = last_argmax([(h[k] - l[k]) * [100, 100, 70, 50][k] for k in range(4)])
        if h[i] - l[i] <= 1 or count > limit:
            return 'open %d %d' % (count, z)
        r_l, r_h = list(l), list(h)
        mid = (l[i] + h[i]) // 2
        b_h = list(h); b_h[i] = mid
        r_l[i] = mid
        if i in (1, 2):
            stack.append((l, b_h)); stack.append((r_l, r_h))
        else:
            stack.append((r_l, r_h)); stack.append((l, b_h))
    return 'pass %d %d' % (count, best)


def leaf_solve(t, g, price, limit, goal, base, probes):
    stack = [[(-S, S)] * 4]
    nodes = 0
    least = None
    while stack:
        cell = stack.pop()
        res = CS.leaf_cell(t, g, price, base, probes, cell)
        if res is None:
            continue
        (c, b), (d, y), (e, r), (u, v) = cell
        c = max(c, -r); e = max(e, -b)
        wmax = CS.side(min(max(0, c), b))
        y = min(y, wmax); d = max(d, -wmax)
        nodes += 1
        ch = res[0]
        if ch >= goal:
            least = ch if least is None else min(least, ch)
            continue
        cell = [(c, b), (d, y), (e, r), (u, v)]
        j = last_argmax([(cell[k][1] - cell[k][0]) * [14, 13, 11, 8][k] for k in range(4)])
        if nodes > limit or cell[j][1] - cell[j][0] <= 1:
            return 'open %d %d' % (nodes, ch)
        mid = (cell[j][0] + cell[j][1]) // 2
        second = list(cell); second[j] = (mid, cell[j][1]); cell[j] = (cell[j][0], mid)
        stack.append(cell); stack.append(second)
    return 'pass %d %d' % (nodes, least)


# ------------------------------------------------------------- inputs
def lens_input(R, kind):
    if kind == 'obtuse':
        qa = R.randint(500, 2400) * 1000
        k = 3
    else:
        qa = R.randint(650, 2000) * 1000
        k = 4 if kind == 4 else 5
    width = R.choice([2000, 5000, 10000])
    i, j = qa, qa + width
    cq = CL.direction(i)[0] + 1
    capv = CL.cap_cheb(k, cq)
    hmax = capv * 1000 // T
    lo_n = R.randint(333, max(334, min(hmax - 5, 900)))
    hi_n = min(1000, lo_n + R.choice([5, 20, 40]))
    tau = R.randint(300, 650) * T // 1000
    H = R.choice([4, 6])
    base = R.randint(0, 10**3) * T // 100
    lo = sorted(R.randint(0, base // 2) for _ in range(H + 1)); lo[0] = 0
    hi = sorted(R.randint(0, base // 2) for _ in range(H + 1)); hi[0] = 0
    errbase = R.randint(4, 160) * T
    return dict(cap=capv, tau=tau, wmax=T, qmin=i, qmax=j, errbase=errbase, upper=hi_n * 1000,
                nmin=lo_n * 1000, H=H, lo=lo, hi=hi)


def main():
    arch = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2]).resolve()
    cases = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    R = random.Random(9)
    bins = dict(
        obtuse=build(arch / 'paths' / 'obtuse_lens.rs', out / 'obtuse_lens'),
        s50=build(arch / 'forks' / 's50.rs', out / 's50'),
        s50five=build(arch / 'forks' / 's50five.rs', out / 's50five'),
        short3=build(arch / 'paths' / 'short3.rs', out / 'short3'),
        leaf=build(arch / 'leaf.rs', out / 'leaf'))
    # short3b includes short3.rs by #[path]; build it from a copy beside short3.rs
    s3b = build(arch / 'paths' / 'short3b.rs', out / 'short3b')
    tally = {}
    for kind, name in (('obtuse', 'obtuse'), (4, 's50'), (5, 's50five')):
        for _ in range(cases):
            inp = lens_input(R, kind)
            cols = ([5] if kind == 5 else []) + [inp['cap'], inp['tau'], inp['wmax'], inp['qmin'], inp['qmax'],
                                                 inp['errbase'], inp['upper'], inp['nmin'], inp['H']]
            data = ' '.join(map(str, cols + inp['lo'] + inp['hi']))
            got = json.loads(subprocess.check_output([bins[name]], input=data.encode()))
            mine = region_run(kind, inp['cap'], inp['tau'], inp['wmax'], inp['qmin'], inp['qmax'],
                              inp['errbase'], inp['upper'], inp['nmin'], inp['lo'], inp['hi'])
            if 'prefix' in mine:
                mine['prefix'] = list(mine['prefix'])
            assert got == mine, (name, inp, got, mine)
            key = name + (':pass' if 'surplus' in got else ':failure')
            tally[key] = tally.get(key, 0) + 1
    for refine, exe in ((False, bins['short3']), (True, s3b)):
        for _ in range(cases):
            tau = R.randint(100, 700) * T // 1000
            rays, other = CS.fan(R, tau)
            rr = CS.short3_rows(rays, other, tau)
            g = R.choice([0, R.randint(300, 800) * 1000])
            price = R.choice([6800, 8000])
            goal = R.randint(-30, 5) * T
            limit = 3000
            p = [tau // CS.UNIT, g, price, goal, limit, len(rr)] + [v for row in rr for v in row]
            got = subprocess.check_output([exe], input=' '.join(map(str, p)).encode()).decode().split()
            mine = short3_solve(tau // CS.UNIT, g, price, goal, limit, rr, refine).split()
            assert got[:3] == mine[:3], ('short3', refine, got[:3], mine[:3])
            key = ('short3b' if refine else 'short3') + ':' + got[0]
            tally[key] = tally.get(key, 0) + 1
    for _ in range(cases):
        tau = R.randint(100, 700) * T // 1000
        rays, other = CS.fan(R, tau)
        gm = R.choice([0, R.randint(300, 800)])
        price = R.choice([6800, 8000])
        goal = R.randint(-30, 5) * T
        limit = 3000
        rows = []
        for (z, x, f, w), (o, r) in zip(rays, other):
            if x >= 0:
                continue
            rows.append([-x // CS.SUNIT, f // CS.SUNIT, -(-min(f, o) // CS.SUNIT), w])
        p = [tau // CS.SUNIT, gm * S // 1000, price, len(rows), limit, goal] + [v for row in rows for v in row]
        run = subprocess.run([bins['leaf']], input=' '.join(map(str, p)).encode(), capture_output=True)
        t, base, probes = CS.leaf_probes(rays, other, tau)
        if run.returncode != 0:
            # leaf.rs:6 sqrt_up asserts a non-negative radicand; on a box with no feasible point
            # the probe k=sqrt(1+lam^2-p^2) of savings() can go negative and the kernel aborts.
            # The reader then raises (check_output), i.e. it fails closed.  The port must abort too.
            assert b'leaf.rs:6' in run.stderr, run.stderr[-300:]
            try:
                leaf_solve(t, gm * S // 1000, price, limit, goal, base, probes)
            except AssertionError:
                got = ['abort']
            else:
                raise AssertionError('leaf: kernel aborted, port did not')
        else:
            got = run.stdout.decode().split()
            mine = leaf_solve(t, gm * S // 1000, price, limit, goal, base, probes).split()
            assert got[:3] == mine[:3], ('leaf', got[:3], mine[:3])
        key = 'leaf:' + got[0]
        tally[key] = tally.get(key, 0) + 1
    print('identical outputs', tally)
    print('PASS')


if __name__ == '__main__':
    if len(sys.argv) > 4 and sys.argv[4] == 'control':
        # negative control: a deliberately perturbed transliteration must be told apart
        CL.MUT.add('wcap')
        try:
            main()
        except AssertionError as err:
            print('control detected:', str(err)[:160])
            print('CONTROL PASS')
        else:
            print('CONTROL FAIL: perturbation not detected')
            sys.exit(1)
    else:
        main()
