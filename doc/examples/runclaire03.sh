#!/bin/bash

# In this script we run CLAIRE on two brain images of size
# 128x150x128 with the default settings. For several GPUs, start
# one MPI task per GPU (e.g., LAUNCH="mpirun -np 2").




# define directory for binary (relative path)
bindir=../../bin

# MPI launcher, one MPI task per GPU: mpirun, or srun in a Slurm job, e.g.
# LAUNCH="srun --mpi=pmix -n 1" ./runclaire03.sh (interactive session: add --overlap)
LAUNCH=${LAUNCH:-mpirun -np 1}

# define directory for data (relative path)
datdir=../data

# execute claire with default settings
$LAUNCH $bindir/claire --reference $datdir/brain01.nii.gz --template $datdir/brain02.nii.gz


#### commands explained
# > $LAUNCH  --- MPI launcher (default: mpirun -np 1)
# > $bindir/claire --- name of the binary 
# > --reference <file> --- reference image (fixed image)
# > --template <file> --- template image (image to be registered) 




################################################################
# This script is part of the C++ software
#                        ---  CLAIRE  ---
# For details see https://github.com/andreasmang/claire
################################################################
