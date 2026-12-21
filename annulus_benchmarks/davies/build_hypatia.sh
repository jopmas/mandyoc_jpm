# environment of Mandyoc C++ on hypatia (source it)
module purge
module load gcc/13.2.0-gcc-8.5.0-tnbqzki
module load openmpi/5.0.3-gcc-8.5.0-no4tqjk
export PETSC_DIR=$HOME/opt/petsc
export PETSC_ARCH=optimized-v3.24.1-openmpi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
