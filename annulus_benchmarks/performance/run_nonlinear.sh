#!/usr/bin/env bash
# Wall time of the nonlinear cases of ../surface (rheology 19, magmatism), C++ and Julia alternated, 3 times:
#   seca    30 degree segment, 335 x 71, surface diffusion and melt extraction, 1 rank, 1 and 20 steps
#   ringns  full ring, 1001 x 71, no surface, 4 ranks, 1 and 10 steps
# The time of a step is (t_N - t_1)/(N - 1), so the start (and the compilation of Julia) is left out.
# Julia with fssa_legacy = True, as in ../surface/run.sh. Nothing else may run on the machine meanwhile.
# bash run_nonlinear.sh INPUTS WORKDIR > timings_nonlinear.csv   (INPUTS: the inputs/ of ../surface/make_inputs.py)
set -e
IN=$1; W=$2
MANDYOC=${MANDYOC:-$HOME/opt/mandyoc_jpm/bin/mandyoc}; MANDYOCJLL=${MANDYOCJLL:-$HOME/opt/mandyocjll/bin/mandyocjll}
MPIEXEC=${MPIEXEC:-mpiexec}; export OMP_NUM_THREADS=1
now() { python3 -c 'import time; print(time.time())'; }
echo "case,code,repetition,steps,wall_s"
for rep in 1 2 3; do
  for spec in "seca 1 20" "ringns 4 10"; do
    set -- $spec; case=$1; np=$2; nmax=$3
    for n in 1 $nmax; do for code in cpp jl; do
      d=$W/${case}_${code}_$n; rm -rf "$d"; mkdir -p "$d"; cp "$IN/$case"/* "$d"/
      sed -i.bak "s/^step_max .*/step_max = $n/" "$d/param.txt"
      [ $code = jl ] && echo "fssa_legacy = True" >> "$d/param.txt"
      cd "$d"; t0=$(now)
      if [ $code = cpp ]; then "$MPIEXEC" -n $np "$MANDYOC" > log.txt 2>&1; else julia "$MANDYOCJLL" -n $np > log.txt 2>&1; fi
      echo "$case,$code,$rep,$n,$(python3 -c "print(round($(now) - $t0, 2))")"
    done; done
  done
done
