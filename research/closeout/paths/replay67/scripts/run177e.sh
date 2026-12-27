#!/bin/bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/r67/research/monostable-9-through-13/programme
s=$(date +%s.%N); python3.12 -IBS replay.py primary > /tmp/r67out/replay_primary.out 2>&1; rc=$?; e=$(date +%s.%N); echo "replay_primary rc=$rc t=$(echo "$e - $s"|bc)" >> /tmp/r67out/times177.txt
