#!/bin/sh

# exit when any command fails
set -e

# two processes in z: the surface crosses the limit between them
${MPIEXEC} -n 2 ${MANDYOC} -Px 1 -Pz 2
