#!/usr/bin/env bash
# Runs one case with one code: bash run_case.sh CASE cpp|jl RUNDIR [ranks] [step_max]
#   MANDYOC   (C++ binary, default ../../bin/mandyoc)
#   MANDYOCJLL (Julia launcher, default ~/opt/mandyocjll/bin/mandyocjll)
#   MPIEXEC   (for the C++ code, default mpiexec)
# The inputs are made by make_case.py in RUNDIR/CASE/input; the outputs go to RUNDIR/CASE/CODE.
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
CASE=$1; CODE=$2; RUNDIR=$3; NP=${4:-2}; STEPMAX=$5
MANDYOC=${MANDYOC:-$HERE/../../bin/mandyoc}
MANDYOCJLL=${MANDYOCJLL:-$HOME/opt/mandyocjll/bin/mandyocjll}
MPIEXEC=${MPIEXEC:-mpiexec}
PYTHON=${PYTHON:-python3}
[ -f "$RUNDIR/$CASE/input/param.txt" ] || "$PYTHON" "$HERE/make_case.py" "$CASE" "$RUNDIR/$CASE/input"
OUT=$RUNDIR/$CASE/$CODE
rm -rf "$OUT"; mkdir -p "$OUT"
cp "$RUNDIR/$CASE/input/"{param.txt,interfaces.txt,input_temperature_0.txt} "$OUT/"
[ -n "$STEPMAX" ] && sed -i.bak "s/^step_max .*/step_max = $STEPMAX/" "$OUT/param.txt"
cd "$OUT"
t0=$(date +%s)
if [ "$CODE" = cpp ]; then
    OMP_NUM_THREADS=1 "$MPIEXEC" -n "$NP" "$MANDYOC" > log.txt 2>&1
else
    OMP_NUM_THREADS=1 julia "$MANDYOCJLL" -n "$NP" > log.txt 2>&1
fi
t1=$(date +%s)
echo "$CASE $CODE np=$NP wall=$((t1 - t0)) s" | tee wall_time.txt
