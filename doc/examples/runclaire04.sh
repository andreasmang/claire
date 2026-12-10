#!/bin/bash

# In this script we showcase how to run CLAIRE in parallel.
# We use a neuroimaging dataset. We search for an adequate
# regularization parameter using a binary search. The data
# are two brain images of size 128x150x128.




# define directory for binary (relative path)
bindir=../../bin

# MPI launcher, one MPI task per GPU: mpirun, or srun in a Slurm job, e.g.
# LAUNCH="srun --mpi=pmix -n 1" ./runclaire04.sh (interactive session: add --overlap)
LAUNCH=${LAUNCH:-mpirun -np 1}

# define directory for data (relative path)
datdir=../data

# execute claire with default settings in parallel
$LAUNCH $bindir/claire --reference $datdir/brain01.nii.gz --template $datdir/brain02.nii.gz --beta-search binary


#### commands explained
# > $LAUNCH  --- MPI launcher (default: mpirun -np 1)
# > $bindir/claire --- name of the binary 
# > --reference <file> --- reference image (fixed image)
# > --template <file> --- template image (image to be registered) 
# > --beta-search binary --- use binary search with default bound to 
#                      identify an adequate regularization 
#                      parameter (see output of solver) 




################################################################
# This script is part of the C++ software
#                        ---  CLAIRE  ---
# For details see https://github.com/andreasmang/claire
################################################################
