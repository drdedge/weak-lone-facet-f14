#!/bin/bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/r67/research/monostable-9-through-13/programme
run(){ name=$1; shift; s=$(date +%s.%N); ( "$@" ) > /tmp/r67out/$name.out 2>&1; rc=$?; e=$(date +%s.%N); echo "$name rc=$rc t=$(echo "$e - $s"|bc)" >> /tmp/r67out/times177.txt; }
run twins_verify python3.12 -IBS twins/verify.py
run split38_ext python3.12 -IBS split38/verify_extensions.py
run other_verify python3.12 -IBS other/verify.py
run other_angles python3.12 -IBS other/check_angles.py
run other_shift python3.12 -IBS other/check_shift.py
run check38_scope python3.12 -IBS rotation/check38_scope.py
run interface47 python3.12 -IBS rotation/interface47.py
run audit38_templates python3.12 -IBS audit38/audit.py templates
run audit38_ext python3.12 -IBS audit38/audit.py extensions
