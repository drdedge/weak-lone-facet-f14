#!/bin/bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/r67/research/monostable-9-through-13/programme
run(){ name=$1; shift; s=$(date +%s.%N); ( "$@" ) > /tmp/r67out/$name.out 2>&1; rc=$?; e=$(date +%s.%N); echo "$name rc=$rc t=$(echo "$e - $s"|bc)" >> /tmp/r67out/times177.txt; }
if [ "$1" = A ]; then
run check9 python3.12 -IBS rotation/check9.py
run check56 python3.12 -IBS audit38/check56.py
run check38_replay python3.12 -IBS rotation/check38_replay.py
run audit47 python3.12 -IBS audit38/audit47.py
run replay_primary python3.12 -IBS replay.py primary
else
run replay_audit python3.12 -IBS replay.py audit
run dp5 python3.12 -IBS dp-audit/replay.py 5
fi
