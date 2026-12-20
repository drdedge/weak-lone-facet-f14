"""Offline replay. Run python -IBS verify.py from a fresh extraction."""
import hashlib
from pathlib import Path
import subprocess
import sys
import time

root = Path(__file__).resolve().parent


def check():
    actual = [hashlib.sha256(p.read_bytes()).hexdigest() + '  ' + p.relative_to(root).as_posix()
              for p in root.rglob('*') if p.is_file() and p != root / 'SHA256']
    if sorted(actual) != sorted((root / 'SHA256').read_text().splitlines()):
        raise ValueError('changed package')


def run(args, cwd):
    return subprocess.check_output([sys.executable, '-IBS', *args.split()],
                                   cwd=root / cwd).replace(b'\r\n', b'\n')


def replay(route, job):
    start = time.monotonic()
    if route == 'section':
        data = run('phase2/proof/replay.py ' + job, '.')
        if job == 'spines':
            data = data.replace(b'\nOmitted: \n', b'\nOmitted:\n')
        receipt = 'phase2/proof/receipts/' + job + '.log'
    elif route == 'upper':
        data = run('consolidation/referee/controls.py research/referee-f13 twelve-cleanroom/controls.json', '.')
        receipt = 'consolidation/referee/controls.txt'
    elif job == 'guard':
        data = run('consolidation/referee/guard_probe.py twelve-cleanroom', '.')
        receipt = 'consolidation/referee/traces.txt'
    else:
        receipt = 'programme/logs/' + job + '.txt'
        if job == 'mutations':
            parts = ['twelve-cleanroom/test_mutations.py', 'programme/smallnorm/mutations.py',
                     'programme/audit38/mutations.py', 'programme/split38/test_mutations.py',
                     'programme/audit38/check56.py']
            data = b''.join((cmd + '\n').encode() + run(cmd, '.') for cmd in parts)
        else:
            data = run('rounding.py' if job == 'rounding' else 'replay.py ' + job, 'programme')
    if data != (root / receipt).read_bytes():
        raise ValueError('transcript mismatch ' + job)
    print('PASS', route, job, len(data), hashlib.sha256(data).hexdigest(),
          round(time.monotonic()-start, 3), flush=True)


if __name__ == '__main__':
    if not (__debug__ and sys.flags.isolated and sys.flags.no_site and sys.flags.dont_write_bytecode):
        raise SystemExit('use python -IBS')
    check()
    mode = (root / 'route').read_text().strip()
    jobs = {'F': 'primary audit mutations guard rounding', 'upper': 'controls',
            'section': 'spines ring high outer walk forks tilt'}[mode].split()
    subset = sys.argv[1:] or jobs
    if len(set(subset)) != len(subset) or not set(subset) <= set(jobs):
        raise SystemExit('unknown or repeated job')
    for name in subset:
        replay(mode, name)
    check()
    print('FULL' if set(subset) == set(jobs) else 'PARTIAL', mode)
