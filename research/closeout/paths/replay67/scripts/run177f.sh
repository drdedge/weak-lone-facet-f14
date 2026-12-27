#!/bin/bash
cd /tmp/r67/research/monostable-9-through-13/programme/rotation
export PATH=/tmp/r67bin:$PATH
s=$(date +%s); timeout 3000 sh run_forks.sh > /tmp/r67out/forks_sh.out 2>&1; rc=$?; echo "run_forks.sh rc=$rc t=$(( $(date +%s)-s ))s" >> /tmp/r67out/times177.txt
s=$(date +%s); timeout 3000 sh run_lower.sh > /tmp/r67out/lower_sh.out 2>&1; rc=$?; echo "run_lower.sh rc=$rc t=$(( $(date +%s)-s ))s" >> /tmp/r67out/times177.txt
