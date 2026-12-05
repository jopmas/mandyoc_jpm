#!/usr/bin/env bash
# run.sh CASE CODE NP [legacy]   (inputs in inputs/CASE, runs in CASE_CODE)
export PATH=$HOME/.juliaup/bin:/opt/miniconda3/envs/tapioca/bin:$PATH OMP_NUM_THREADS=1
cd $HOME/annulus_surf; d=$1_$2; rm -rf $d; mkdir $d; cp inputs/$1/* $d/; cd $d
[ "$2" = jl ] && echo "fssa_legacy = True" >> param.txt
t0=$(date +%s)
if [ "$2" = cpp ]; then mpiexec -n $3 $HOME/opt/mandyoc_jpm/bin/mandyoc > log.txt 2>&1; else julia $HOME/opt/mandyocjll/bin/mandyocjll -n $3 > log.txt 2>&1; fi
echo "$d exit=$? wall=$(($(date +%s)-t0)) s" | tee -a $HOME/annulus_surf/done.txt
