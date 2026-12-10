#!/bin/bash

# In this script we execute CLAIRE for a synthetic test problem.

# define directory for binary (relative path)
bindir=../../bin

# MPI launcher, one MPI task per GPU: mpirun, or srun in a Slurm job, e.g.
# LAUNCH="srun --mpi=pmix -n 1" ./runclaire01.sh (interactive session: add --overlap)
LAUNCH=${LAUNCH:-mpirun -np 1}

# execute claire with default settings
$LAUNCH $bindir/claire --synthetic 0


#### commands explained
# > $bindir/claire --- name of the binary 
# > --synthetic 0  --- select synthetic test problem 




################################################################
# This script is part of the C++ software
#                        ---  CLAIRE  ---
# For details see https://github.com/andreasmang/claire
################################################################
