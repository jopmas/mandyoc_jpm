#!/bin/bash
#SBATCH --job-name=davies
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --hint=nomultithread
#SBATCH --output=slurm_%j.log
# one case: sbatch run_case.slurm <repo> <folder with param.txt, interfaces.txt and input_temperature_0.txt>
source $1/annulus_benchmarks/davies/build_hypatia.sh
cd $2
start=$(date +%s)
mpirun -n $SLURM_NTASKS --map-by :OVERSUBSCRIBE $1/bin/mandyoc > log.txt 2>&1
echo "exit=$? wall=$(( $(date +%s) - start )) s on $(hostname)"
