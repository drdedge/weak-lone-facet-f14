"""Run jobs.tsv with N worker processes. Resumable: a job whose log ends in 'rc=0' is skipped.

Usage (from any directory; Python 3.8+, standard library only):
    python3 -IB run_local.py --workers 18
On Windows use `py -3 -IB run_local.py --workers 18`. Logs are written to logs_local/<job>.log.
Stop it at any time (Ctrl-C) and start it again with the same command: finished jobs are
kept and only the unfinished ones run again, from the start of each job.
"""
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

HERE = Path(__file__).resolve().parent
KERNELS = HERE.parent            # lf66d/, which holds cov4.py, cov4b.py, cov5.py, tpk.py, tpk5.py
LOGS = HERE / 'logs_local'


def done(log):
    try:
        return log.read_text(encoding='utf-8').rstrip().endswith('rc=0')
    except OSError:
        return False


def run(job, script, args):
    log = LOGS / (job + '.log')
    if done(log):
        return job, 'skip'
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    cmd = [sys.executable, '-IB', (KERNELS / script).as_posix()] + args
    t0 = time.time()
    with open(log, 'w', encoding='utf-8') as f:
        f.write('# ' + ' '.join([script] + args) + '\n')
        f.flush()
        rc = subprocess.call(cmd, stdout=f, stderr=subprocess.STDOUT, cwd=str(LOGS))
        f.write('wall %.0f s\nrc=%d\n' % (time.time() - t0, rc))
    return job, 'rc=%d' % rc


def main():
    n = int(sys.argv[sys.argv.index('--workers') + 1]) if '--workers' in sys.argv else os.cpu_count()
    LOGS.mkdir(exist_ok=True)
    jobs = []
    for line in (HERE / 'jobs.tsv').read_text(encoding='utf-8').splitlines():
        if line.strip():
            c = line.split('\t')
            jobs.append((c[0], c[1], c[2:]))
    print('jobs', len(jobs), 'workers', n, flush=True)
    with ThreadPoolExecutor(max_workers=n) as ex:
        futs = [ex.submit(run, *j) for j in jobs]
        for k, fu in enumerate(as_completed(futs), 1):
            job, st = fu.result()
            print('%4d/%d %s %s %s' % (k, len(jobs), time.strftime('%H:%M:%S'), job, st), flush=True)
    print('ALL JOBS FINISHED; now run check_local.py', flush=True)


if __name__ == '__main__':
    main()
