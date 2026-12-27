#!/bin/bash
# usage: mh_run.sh <chain> ; each line: name|cwd|script args
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PATH=/tmp/r67bin:$PATH
H="$(cd "$(dirname "$0")/.." && pwd)/margin_harness67.py"
R=/tmp/r67/research/monostable-9-through-13
mkdir -p /tmp/r67out/mh
while IFS='|' read name cwd cmd; do
  [ -z "$name" ] && continue
  cd $R/$cwd; s=$(date +%s)
  python3.12 -IBS $H $R/$cwd/$cmd > /tmp/r67out/mh/$name.out 2> /tmp/r67out/mh/$name.err; rc=$?
  echo -e "$name\t$rc\t$(( $(date +%s)-s ))" >> /tmp/r67out/mh/times.tsv
done < $1
