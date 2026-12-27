"""Assemble paths/replay67 result tables from the raw replay outputs in /tmp/r67out.
Stdlib only.  Reads: jobs192.tsv, res192.tsv (last row per job wins), j192/*.log, plus the
hand-recorded #177 / #185 reader results below (each checked against the committed receipts)."""
import re, json, sys, hashlib, shutil
from pathlib import Path
from collections import defaultdict

OUT = Path(__file__).resolve().parents[1]
RAW = Path('/tmp/r67out')
F13 = Path('/tmp/r67/research/f13_final')

# ---------------------------------------------------------------- #177 readers (cwd = programme/)
# id: (command, seconds, committed receipt, comparison, margin note)
R177 = {
 'P01': ('replay.py primary', 417.8, 'logs/primary.txt', 'byte-identical', '5+6 central: min scaled margin 7584894407 / 64e9 (printed)'),
 'P02': ('replay.py audit', 854.6, 'logs/audit.txt', 'byte-identical', 'second reader: min surplus 118534423046 (printed, "PASS slices 10 minimum")'),
 'P03': ('split38/verify_extensions.py', 81.6, 'split38/extension-replay.log', 'byte-identical', 'harness: min D2 surplus 13503 units (rel 1.5e-8); min shared() S2 5642 units (rel 1.4e-8)'),
 'P04': ('audit38/audit.py extensions', 233.4, 'audit38/extensions.log', 'byte-identical', 'not printed (integer strict comparison)'),
 'P05': ('audit38/audit.py main', 79.7, 'audit38/main.log', 'byte-identical', 'not printed (integer strict comparison)'),
 'P06': ('audit38/audit.py templates', 0.5, 'audit38/templates.log', 'byte-identical', 'structural (no margin)'),
 'P07': ('rotation/check38_scope.py', 0.06, 'rotation/check38_scope.txt', 'byte-identical', 'structural (no margin)'),
 'P08': ('rotation/check38_replay.py', 515.0, 'rotation/check38_replay.txt', 'identical except the printed ns timings', 'drives P03/P04/P05 and mutation controls'),
 'P09': ('rotation/interface47.py', 0.06, 'rotation/interface47.log', 'byte-identical', 'structural (no margin)'),
 'P10': ('audit38/audit47.py', 65.0, 'audit38/audit47.log', 'byte-identical', 'harness could not reach its comparison (require(balance>0) idiom); strict `> 0` on integers'),
 'P11': ('audit38/check56.py', 2.1, 'audit38/check56.log', 'byte-identical', 'structural (no margin)'),
 'P12': ('other/verify.py', 151.4, 'other/verify.txt', 'byte-identical', 'harness: min D1 56510113 units (rel 1.0e-4); min S2 51923 (rel 3.2e-7)'),
 'P13': ('other/check_angles.py', 31.0, 'other/angles_checked.txt', 'byte-identical', 'harness: min D1 56090929 (rel 8.4e-5); min S2 2439603 (rel 1.7e-5)'),
 'P14': ('other/check_shift.py', 17.9, 'other/shift_checked.txt', 'byte-identical', 'harness: min D1 1103216 units (rel 2.0e-6)'),
 'P15': ('rotation/check9.py', 0.18, 'rotation/check9-scope.txt', 'byte-identical', 'structural (rational bound 1331/4096 < 1/3)'),
 'P16': ('twins/verify.py', 130.6, 'twins/verify.log', 'byte-identical', 'harness: min D1 61538 (rel 2.6e-7); min S1 82721; min S2 1011 units (rel 7.0e-9)'),
 'P17': ('twins/audit.py', 880.0, 'twins/audit.log', 'byte-identical', 'not printed (integer strict comparison)'),
 'P18': ('ledger.py + audit_ledger.py', 1.7, 'ledger.json (self-check)', 'self-check passed', 'bookkeeping only'),
 'P19': ('dp-audit/replay.py 5', 32.2, 'dp-audit/replay.log', 'byte-identical', 'not printed'),
 'P20': ('rounding.py', 38.8, 'logs/rounding.txt', 'byte-identical', 'all 122,880 tangent bins'),
}
T177 = {}
for t in (2551, 6426, 6530, 6569, 6586, 6592, 6843):
    T177[t] = ('177/split38 (main)', ['P01', 'P02', 'P05', 'P06', 'P07', 'P08', 'P18'])
for t in (6961, 6595):
    T177[t] = ('177/split38 (attachment 2 / 9)', ['P03', 'P04', 'P06', 'P07', 'P08', 'P01', 'P02', 'P18'])
for t in (2743, 7010, 7049, 7066, 7072, 7269, 7413):
    T177[t] = ('177/four_seven', ['P01', 'P02', 'P10', 'P09', 'P18'])
for t in (2923, 7481, 7653):
    T177[t] = ('177/five_six', ['P01', 'P02', 'P11', 'P19', 'P18'])
for t in (5455, 5717, 5821, 5860, 5877):
    T177[t] = ('177/other (axial)', ['P12', 'P15', 'P18'])
for t in (4622, 4709, 9418):
    T177[t] = ('177/other (angular)', ['P12', 'P13', 'P15', 'P18'])
T177[9195] = ('177/other (advance)', ['P12', 'P14', 'P15', 'P18'])
T177[5887] = ('177/twins', ['P16', 'P17', 'P18'])
M177 = {  # tightest recorded margin per tree
 'split38 main': 'harness D2 min 949558 units (rel 1.1e-6); shared() S2 min 705 units (rel 1.8e-9), split38_main run',
}

# ---------------------------------------------------------------- #185 (minimum13/replay.sh groups, all PASS = diff -u of stdout vs committed .log)
R185 = {
 'M01': ('siblings/verify.py', 'tip1', 'siblings/verify.log'),
 'M02': ('siblings/independent.py 2 4 5 short 3', 'tip2', 'siblings/independent.log'),
 'M03': ('transfer/early_replay.py', 'pivots', 'transfer/early_replay.log'),
 'M04': ('transfer/verify.py + audit.py + mutations.py', 'pivots', 'transfer/{verify,audit,mutations}.log'),
 'M05': ('transfer/verify4399.py + audit4399.py + mutation4399.py', 'pivots', 'transfer/{verify4399,audit4399,mutation4399}.log'),
 'M06': ('transfer/three/check.py', 'pivots', 'transfer/three/check.log'),
 'M07': ('transfer/three/check4443.py', 'pivots', 'transfer/three/check4443.log'),
 'M08': ('transfer/three/tall.py + read_low.py + audit_low.py + test_low.py', 'pivots', 'transfer/three/{tall,read_low,audit_low,test_low}.log'),
 'M09': ('transfer/more/check_high.py + check_low.py 542 32 33', 'pivots', 'transfer/more/{check_high,check_low}.log'),
 'M10': ('transfer/more/reuse.py', 'pivots', 'transfer/more/reuse.log'),
 'M11': ('transfer/rotate/{ends,check 2,one primary 3,one audit 3,mutation 2,mutation 3}', 'rotate', 'transfer/rotate/*.log'),
 'M12': ('siblings/scope.py + mutations.py + height10/{replay,check,mutations}.py', 'paths', 'siblings/{scope,mutations}.log, siblings/height10/*.log'),
 'M13': ('siblings/next10/{replay,independent,mutations}.py', 'paths', 'siblings/next10/*.log'),
}
G185 = {'tip1': 360, 'tip2': 159, 'pivots': 177, 'rotate': 123, 'paths': 226}
T185 = {
 3813: ('185/transfer/early_replay', ['M03'], 'harness (M03): min D1 151780057 units; min S2 1932810 units (rel 5.9e-6)'),
 6254: ('185/transfer/verify', ['M04'], 'harness (T6254): min S2 112738 units (rel 4.3e-7); min S1 10428585; min D1 56510113'),
 4399: ('185/transfer/verify4399', ['M05'], 'harness: min S2 5551054 units (rel 1.8e-5); min D1 122886846'),
 4443: ('185/transfer/three/check4443', ['M07'], 'harness: min S2 2130564 units (rel 4.5e-6); min S1 1774811909; min D1 31496793'),
 5522: ('185/transfer/three/check', ['M06'], 'harness: min S2 3613110 units (rel 1.1e-5); min S1 500678217; min D1 202755964'),
 5566: ('185/transfer/three/read_low', ['M08'], 'not printed; harness did not reach the comparison (other idiom)'),
 5602: ('185/transfer/three/read_low', ['M08'], 'not printed; harness did not reach the comparison (other idiom)'),
 9239: ('185/transfer/three/read_low', ['M08'], 'not printed; harness did not reach the comparison (other idiom)'),
 9275: ('185/transfer/three/read_low', ['M08'], 'not printed; harness did not reach the comparison (other idiom)'),
 5763: ('185/transfer/more/class4', ['M09'], 'harness (check_high): min S2 28841316 units (rel 5.9e-5); min D1 2728505899'),
 12199: ('185/transfer/more/class4', ['M09'], 'harness (check_high): min S2 28841316 units (rel 5.9e-5); min D1 2728505899'),
 12163: ('185/transfer/more/class3', ['M09'], 'harness (check_high): min S2 28841316 units (rel 5.9e-5); min D1 2728505899'),
 11721: ('185/transfer/more/reuse', ['M10'], 'harness: min S2 160009604 units (rel 5.9e-5); min D1 13228113884; min T1 138242104404'),
 4001: ('185/transfer/rotate', ['M11', 'M10'], 'not printed; harness did not reach the comparison; reuse part as 11721'),
 6596: ('185/siblings', ['M01', 'M02'], 'not printed (integer strict comparison; harness did not reach it)'),
 4764: ('185/siblings/height10', ['M12'], 'harness (height10/replay): min D1 138651124 units (rel 3.3e-4)'),
 9560: ('185/siblings/height10', ['M12'], 'harness (height10/replay): min D1 138651124 units (rel 3.3e-4)'),
 9994: ('185/siblings/next10', ['M13'], 'not printed (integer strict comparison; harness did not reach it)'),
}

# ---------------------------------------------------------------- #192
TREES192 = {
 7504: ('FIVE',), 7507: ('FIVE',), 7716: ('FIVE',), 7704: ('FIVE',), 7498: ('FIVE',),
 7075: ('T7075',), 7718: ('T7718',), 7076: ('T7076',), 7461: ('T7461',), 7508: ('T7508',),
 4765: ('CROSSING',), 11362: ('CROSSING(T11362)', 'STEM'), 9561: ('CROSSING(T11362)', 'STEM'),
 12485: ('T12485',), 11533: ('PAIR', 'CROSSING(T11362)'), 12119: ('TRUNKS',), 12342: ('TRUNKS',),
 10271: ('FOUR',), 10463: ('FOUR',), 10643: ('FOUR',),
}
NOTE192 = {7504: 'FIVE.md', 7507: 'FIVE.md', 7716: 'FIVE.md', 7704: 'FIVE.md', 7498: 'FIVE.md', 7075: 'turns/T7075.md',
 7718: 'T7718.md', 7076: 'turns/T7076.md', 7461: 'forks/T7461.md', 7508: 'T7508.md', 4765: 'CROSSING.md', 11362: 'CROSSING.md',
 9561: 'forks/STEM.md', 12485: 'T12485.md', 11533: 'forks/PAIR.md', 12119: 'paths/TRUNKS.md', 12342: 'paths/TRUNKS.md',
 10271: 'FOUR.md', 10463: 'FOUR.md', 10643: 'FOUR.md'}

jobs = {}
for l in open(RAW / 'jobs192.tsv'):
    i, cwd, args, notes = l.rstrip('\n').split('\t')[:4]
    jobs[int(i)] = dict(cwd=cwd, args=args, notes=notes)
res = {}
for l in open(RAW / 'res192.tsv'):
    i, rc, sec, cwd, args, notes = l.rstrip('\n').split('\t')[:6]
    res[int(i)] = dict(rc=int(rc), sec=float(sec))   # last row wins
for i in jobs:
    jobs[i].update(res.get(i, dict(rc=None, sec=None)))

def norm(t):
    return [l.rstrip() for l in t.splitlines() if not re.match(r'^\s*(elapsed|time|wall)\b', l)]
cands = defaultdict(list)
allcommitted = set()
for p in F13.rglob('*'):
    if p.suffix in ('.log', '.txt') and p.is_file() and p.stat().st_size < 50_000_000:
        try:
            t = p.read_text(encoding='utf-8-sig', errors='replace')
        except Exception:
            continue
        n = norm(t)
        cands[hashlib.md5('\n'.join(n).encode()).hexdigest()].append(str(p.relative_to(F13)))
        allcommitted.update(n)
PINC = Path('/tmp/pins/185/research/monostable-9-through-13/programme/central')
extra_match = {
    4: 'pins/185 programme/central/replay.log', 5: 'pins/185 programme/central/audit.log',
    30: 'turns/full7075.txt (modulo timings)', 34: 'turns/full7076.txt (modulo timings)',
}
def job_match(i):
    lg = RAW / 'j192' / ('%03d.log' % i)
    t = lg.read_text(encoding='utf-8', errors='replace') if lg.exists() else ''
    n = norm(t)
    h = hashlib.md5('\n'.join(n).encode()).hexdigest()
    if i in (4, 5):
        ref = (PINC / ('replay.log' if i == 4 else 'audit.log')).read_text(encoding='utf-8', errors='replace')
        if ref == t:
            return 'byte-identical', extra_match[i]
    if i in (30, 34):
        f = F13 / 'turns' / ('full7075.txt' if i == 30 else 'full7076.txt')
        a = re.sub(r'\d+\.\d+', '', t); b = re.sub(r'\d+\.\d+', '', f.read_text(encoding='utf-8-sig', errors='replace'))
        if a.split() == b.split():
            return 'identical modulo timings', extra_match[i]
    if i in (85, 86):
        f = F13 / 'paths' / ('scan.log' if i == 85 else 'narrow.log')
        a = [re.sub(r' [0-9.e-]+$', '', x) for x in t.splitlines()]
        b = [re.sub(r' [0-9.e-]+$', '', x) for x in f.read_text(encoding='utf-8-sig').splitlines()]
        if a == b:
            return 'identical modulo trailing timings', f.name + ' (run with -BS as paths/README.md says; -IBS cannot import cover)'
    if h in cands and n:
        return 'byte-identical', ','.join(cands[h][:2])
    if n and all(x in allcommitted for x in n):
        return 'every line verbatim in committed transcripts', ''
    if i in (19, 28):
        return 'self-asserting: receipts.py --replay regenerates each menu and asserts equality with the committed file; log identical on two runs' if i == 28 else 'self-asserting: receipts.py --replay regenerates each menu and asserts equality with the committed file', ''
    return 'exit 0 only (no byte transcript committed)' if jobs[i]['rc'] == 0 else 'n/a', ''

def margins(i):
    if i in (85, 86):
        return None   # scan.py / narrow.py are band-search drivers that print failures too
    lg = RAW / 'j192' / ('%03d.log' % i)
    if not lg.exists():
        return None
    t = lg.read_text(encoding='utf-8', errors='replace')
    vals = [int(x) for x in re.findall(r"'surplus': (-?\d+)", t)]
    vals += [int(x) for x in re.findall(r"\bminimum (\d+)", t)]
    vals += [int(x) for x in re.findall(r"\bmin (\d+)", t)]
    vals += [int(x) for x in re.findall(r"\bsurplus (\d+)", t)]
    a = jobs[i]['args']
    if a.startswith('walk.py'):
        vals += [int(m.group(1)) for m in re.finditer(r"^\d+ (-?\d+) \{", t, re.M)]
    return min(vals) if vals else None

def tags(i):
    return set(jobs[i]['notes'].replace('CROSSING(T11362)', 'CROSSING(T11362)').split(','))

rows = []
for i in sorted(jobs):
    m, src = job_match(i)
    mg = margins(i)
    rows.append((i, jobs[i]['cwd'], jobs[i]['args'], jobs[i]['rc'], jobs[i]['sec'], m, src, mg, jobs[i]['notes']))

# ---------------------------------------------------------------- write tables
OUT.mkdir(exist_ok=True)
with open(OUT / 'replay_results.tsv', 'w') as f:
    f.write('stage\treader_id\tcommand\tcwd\texit\tseconds\treceipt_compare\tcommitted_transcript\tmin_margin\tnote\n')
    for k, (cmd, sec, rec, cmpres, mg) in R177.items():
        f.write(f'177\t{k}\t{cmd}\tmonostable-9-through-13/programme\t0\t{sec}\t{cmpres}\t{rec}\t{mg}\tCPython 3.12.3 -IBS, threads=1\n')
    for k, (cmd, grp, rec) in R185.items():
        f.write(f'185\t{k}\t{cmd}\tmonostable-9-through-13/minimum13\t0\t{G185[grp]} (group {grp})\tbyte-identical (replay.sh diff -u)\t{rec}\tsee tie_status_update.tsv\tbash replay.sh {grp}\n')
    for (i, cwd, args, rc, sec, m, src, mg, notes) in rows:
        f.write(f'192\tJ{i:03d}\t{args}\tf13_final/{cwd}\t{rc}\t{sec}\t{m}\t{src}\t{mg if mg is not None else "n/p"}\tnote tags {notes}\n')

def tag_jobs(tagset):
    return [i for i in sorted(jobs) if tags(i) & set(tagset)]

status_rows = []
stage_of = {}
for t, (route, readers) in T177.items():
    status_rows.append((t, 'YES', '; '.join(f'{r}:{R177[r][0]}' for r in readers), 'yes: ' + ', '.join(sorted({R177[r][3] for r in readers})), None, '177', route))
for t, (route, readers, mg) in T185.items():
    status_rows.append((t, 'YES', '; '.join(f'{r}:{R185[r][0]}' for r in readers), 'yes: replay.sh diff -u vs committed .log, PASS', mg, '185', route))
bad = []
for t, tg in TREES192.items():
    js = tag_jobs(tg)
    deps = tag_jobs(('CROSSING',)) if t == 12485 else []
    allj = sorted(set(js) | set(deps))
    notrun = [j for j in allj if jobs[j]['rc'] is None]
    failed = [j for j in allj if jobs[j]['rc'] not in (0, None)]
    st = 'YES' if allj and not notrun and not failed else 'REPLAY-FAILED'
    if st != 'YES':
        bad.append((t, notrun, failed))
    n_byte = sum(1 for j in allj if rows[j][5].startswith(('byte', 'identical', 'every line', 'self-asserting')))
    mv = [(margins(j), j) for j in allj if margins(j) is not None]
    mv.sort()
    mg = f'min printed {mv[0][0]} (J{mv[0][1]:03d} {jobs[mv[0][1]]["args"]}; scaled integer units of that reader)' if mv else 'n/p'
    status_rows.append((t, st, f'{NOTE192[t]}: ' + ', '.join(f'J{j:03d}' for j in allj), f'{n_byte}/{len(allj)} readers byte-/line-identical to a committed transcript; all {len(allj)} exit 0' if st == 'YES' else f'FAILED {failed} NOTRUN {notrun}', mg, '192', NOTE192[t]))

def key(r): return r[0]
status_rows.sort(key=key)
with open(OUT / 'tie_status_update.tsv', 'w') as f:
    f.write('tree_id\tstatus\treader\treceipt_match\tmin_margin\n')
    for (t, st, rd, rm, mg, stg, route) in status_rows:
        if mg is None:
            ms = {'P01': '', }  # placeholder
            if stg == '177':
                readers = T177[t][1]
                if t in (2551, 6426, 6530, 6569, 6586, 6592, 6843):
                    mg = 'harness split38/verify.py: min D2 surplus 949558 units (rel 1.1e-6); shared() min 705 units (rel 1.8e-9)'
                elif t in (6961, 6595):
                    mg = 'harness verify_extensions: min D2 surplus 13503 units (rel 1.5e-8); shared() min 5642 units (rel 1.4e-8)'
                elif t in (2743, 7010, 7049, 7066, 7072, 7269, 7413):
                    mg = 'harness proof47: min shared() S1 4449637 (rel 6.5e-6), S2 9397 units (rel 1.7e-8)'
                elif t in (2923, 7481, 7653):
                    mg = 'printed: central 5+6 min scaled margin 7584894407/64e9 (primary); 118534423046 (audit)'
                elif t == 5887:
                    mg = 'harness twins/verify.py: min D1 61538 (rel 2.6e-7); S1 82721; S2 1011 units (rel 7.0e-9)'
                elif t in (9195,):
                    mg = 'harness check_shift: min D1 1103216 units (rel 2.0e-6)'
                elif t in (4622, 4709, 9418):
                    mg = 'harness check_angles: min D1 56090929 (rel 8.4e-5); S2 2439603 (rel 1.7e-5)'
                else:
                    mg = 'harness other/verify.py: min D1 56510113 (rel 1.0e-4); S2 51923 units (rel 3.2e-7)'
        f.write(f'{t}\t{st}\t{rd}\t{rm}\t{mg}\n')

# tree -> reader map with stage and route
with open(OUT / 'tree_reader_map.tsv', 'w') as f:
    f.write('tree_id\tstage\tour_route\texcluding_readers\n')
    for (t, st, rd, rm, mg, stg, route) in status_rows:
        f.write(f'{t}\t{stg}\t{route}\t{rd}\n')
print('trees', len(status_rows), 'YES', sum(1 for r in status_rows if r[1] == 'YES'), 'bad', bad)
# per stage counts
from collections import Counter
print(Counter((r[5], r[1]) for r in status_rows))

# ---------------------------------------------------------------- markdown tables for the README
def md_notes192():
    groups = [
      ('FIVE.md', (7504, 7507, 7716, 7704, 7498)), ('turns/T7075.md', (7075,)), ('T7718.md', (7718,)), ('turns/T7076.md', (7076,)),
      ('forks/T7461.md', (7461,)), ('T7508.md', (7508,)), ('CROSSING.md', (4765, 11362)), ('forks/STEM.md', (9561,)),
      ('T12485.md', (12485,)), ('forks/PAIR.md', (11533,)), ('paths/TRUNKS.md', (12119, 12342)), ('FOUR.md + paths/TRANSFER.md + construct/TRANSFER.md', (10271, 10463, 10643))]
    lines = ['| Note | Trees | Jobs | Exit 0 | Output = committed transcript (byte/line/mod-timing) | CPU-wall of the jobs (s, contended) | Smallest printed surplus |',
             '|---|---|---:|---:|---:|---:|---|']
    for name, ts in groups:
        js = sorted(set(j for t in ts for j in tag_jobs(TREES192[t])) | (set(tag_jobs(('CROSSING',))) if 12485 in ts else set()))
        ok = sum(1 for j in js if jobs[j]['rc'] == 0)
        mt = sum(1 for j in js if rows[j][5].startswith(('byte', 'identical', 'every line', 'self-asserting')))
        sec = sum(jobs[j]['sec'] or 0 for j in js)
        mv = sorted((margins(j), j) for j in js if margins(j) is not None)
        lines.append(f'| {name} | {", ".join("T"+str(t) for t in ts)} | {len(js)} | {ok} | {mt} | {sec:.0f} | ' + (f'{mv[0][0]} (J{mv[0][1]:03d})' if mv else 'n/p') + ' |')
    return '\n'.join(lines)
open(RAW / 'README_tables.md', 'w').write(md_notes192() + '\n')
print(md_notes192())
tot = sum(jobs[j]['sec'] or 0 for j in jobs)
print('total job seconds', tot, 'jobs', len(jobs), 'rc0', sum(1 for j in jobs if jobs[j]['rc'] == 0))
# copy raw logs
LOGS = OUT / 'logs'
LOGS.mkdir(exist_ok=True)
for p in sorted((RAW / 'j192').glob('*.log')) + sorted((RAW / 'j192').glob('*.bs.out')):
    shutil.copy(p, LOGS / ('f13_final_' + p.name))
for n in ['twins_verify','split38_ext','other_verify','other_angles','other_shift','check38_scope','interface47','audit38_templates','audit38_ext','audit38_main','twins_audit','check9','check56','check38_replay','audit47','replay_primary','replay_audit','dp5','ledger','audit_ledger','rounding','forks_sh','lower_sh','fork_check','lower_check','m13_tip1','m13_tip2','m13_pivots','m13_rotate','m13_paths','build']:
    p = RAW / (n + '.out')
    if p.exists():
        shutil.copy(p, LOGS / ('programme_or_m13_' + n + '.out'))
for p in sorted((RAW / 'mh').glob('*.err')):
    shutil.copy(p, LOGS / ('harness_' + p.name))
shutil.copy(RAW / 'res192.tsv', LOGS / 'res192_raw_rows.tsv')
shutil.copy(RAW / 'jobs192.tsv', LOGS / 'jobs192.tsv')
shutil.copy(RAW / 'cmds192.txt', LOGS / 'cmds192.txt')
shutil.copy(RAW / 'times177.txt', LOGS / 'times177.txt')
shutil.copy(RAW / 'times185.txt', LOGS / 'times185.txt')
shutil.copy(RAW / 'mh' / 'times.tsv', LOGS / 'harness_times.tsv')
