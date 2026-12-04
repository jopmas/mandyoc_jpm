#!/usr/bin/env bash
# Wall time of the full-ring scenario (385 x 65 nodes, 4 ranks): 1 and 51 steps, C++ and Julia alternated, 3 times.
# The time of a step is (t_51 - t_1)/50, so the start (and the compilation of Julia) is left out.
# bash run_benchmark.sh WORKDIR    (MANDYOC, MANDYOCJLL and MPIEXEC as in ../hernlund_tackley_2008/run_case.sh)
set -e
HERE=$(cd "$(dirname "$0")" && pwd); W=$1
MANDYOC=${MANDYOC:-$HERE/../../bin/mandyoc}; MANDYOCJLL=${MANDYOCJLL:-$HOME/opt/mandyocjll/bin/mandyocjll}
MPIEXEC=${MPIEXEC:-mpiexec}; export OMP_NUM_THREADS=1
now() { python3 -c 'import time; print(time.time())'; }
for rep in 1 2 3; do for n in 1 51; do for code in cpp jl; do
    d=$W/${code}_$n; rm -rf "$d"; mkdir -p "$d"; cp "$HERE"/input/* "$d"/
    sed -i.bak "s/^step_max .*/step_max = $n/" "$d/param.txt"; cd "$d"
    t0=$(now)
    if [ $code = cpp ]; then "$MPIEXEC" -n 4 "$MANDYOC" > log.txt 2>&1; else julia "$MANDYOCJLL" -n 4 > log.txt 2>&1; fi
    echo "$code,$rep,$n,$(python3 -c "print(round($(now) - $t0, 2))")"
done; done; done
