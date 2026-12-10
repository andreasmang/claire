#!/bin/bash

# In this script we execute CLAIRE for a synthetic test problem.
# We also show how one can execute CLAIRE in parallel for a
# problem size of nx=128x128x128 with 2 MPI tasks (one per GPU;
# on a node with one GPU, the two tasks share it).




# define directory for binary (relative path)
bindir=../../bin

# MPI launcher, one MPI task per GPU: mpirun, or srun in a Slurm job, e.g.
# LAUNCH="srun --mpi=pmix -n 2" ./runclaire02.sh (interactive session: add --overlap)
LAUNCH=${LAUNCH:-mpirun -np 2}

# execute claire with default settings in parallel
# (using 2 MPI tasks)
$LAUNCH $bindir/claire --synthetic 0 --grid-size 128

#### commands explained
# > $LAUNCH    --- MPI launcher (default: mpirun -np 2)
# > $bindir/claire   --- name of the binary 
# > --synthetic <int> --- select synthetic test problem 
# > --grid-size <n>  --- define size of problem
#                        (other possibility: -nx 128x128x128) 




################################################################
# This script is part of the C++ software
#                        ---  CLAIRE  ---
# For details see https://github.com/andreasmang/claire
################################################################
