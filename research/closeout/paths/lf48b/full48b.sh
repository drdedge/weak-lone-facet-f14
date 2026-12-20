#!/bin/bash
# usage: full48b.sh LANE   (LANE a: H32 families; LANE b: H23/H33 + finish)
W=${W:?set W to the scratch dir}
P=$(cd "$(dirname "$0")/.." && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 LF57_CACHE=$W/cache
PY=${PY:?set PY to "<numpy venv python> -BEs -I"}
Z=${Z:?set Z to proof-data.zip}
L=$P/lonefacet_reproof
cd /tmp
if [ "$1" = a ]; then
JOBS="sweep:0,12,16 sweep:40,12,16 sweep:80,12,16 sweep:0,0,12 sweep:40,0,12 sweep:80,0,12"
for z in 0 40 80; do JOBS="$JOBS outside:$z,-2 outside:$z,-3 vertical:$z reverse:$z,0 reverse:$z,1 reverse:$z,2"; done
else
JOBS=""
for z in 0 40 80; do for i in 0 -1 -2 -3 -4 -5 -6; do JOBS="$JOBS duet:$z,$i twin:$z,$i"; done; done
JOBS="$JOBS finish:all"
fi
for jb in $JOBS; do
  fam=${jb%%:*}; arg=${jb#*:}
  tag=$fam.$arg
  if [ -f $W/run/$tag.done ]; then continue; fi
  rm -f $W/run/$tag.jsonl
  $PY $P/lf48b/run48b.py $Z $L $W/run/$tag.jsonl $fam $arg > $W/run/$tag.out 2>&1 && touch $W/run/$tag.done
done
echo LANE $1 END
