#!/bin/bash
export PATH=/tmp/r67bin:$PATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/r67/research/monostable-9-through-13/minimum13
for g in tip1 tip2 pivots rotate paths; do
  s=$(date +%s); bash replay.sh $g > /tmp/r67out/m13_$g.out 2>&1; rc=$?; e=$(date +%s)
  echo "$g rc=$rc t=$((e-s))s" >> /tmp/r67out/times185.txt
done
