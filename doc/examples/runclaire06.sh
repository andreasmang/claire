#!/bin/bash
set -x

# In this script we showcase how to run CLAIRE in parallel.
# We use a neuroimaging dataset. We perform a parameter 
# continuation until we reach a target regularization 
# parameter. We store the velocity field as output.
# The datasets are two brain images of size 128x150x128.

# define directory for binary (relative path)
bindir=../../bin

# MPI launcher, one MPI task per GPU: mpirun, or srun in a Slurm job, e.g.
# LAUNCH="srun --mpi=pmix -n 1" ./runclaire06.sh (interactive session: add --overlap)
LAUNCH=${LAUNCH:-mpirun -np 1}

# define directory for data (relative path)
datdir=../data

# execute claire with default settings in parallel
$LAUNCH $bindir/claire --reference $datdir/brain01.nii.gz --template $datdir/brain02.nii.gz --beta-target 7.750000e-04 -o ./ --save velocity


#### commands explained
# > $LAUNCH   --- MPI launcher (default: mpirun -np 1)
# > $bindir/claire  --- name of the binary 
# > --reference <file> --- reference image (fixed image)
# > --template <file> --- template image (image to be registered) 
# > --beta-target <dbl> --- use continuation in regularization
#                       parameter until target regularization
#                       parameter is reached 
# > -o <folder>     --- output folder
# > --save velocity --- write computed velocities to file: 
#                       velocity-field-x1.nii.gz (x1 component) 
#                       velocity-field-x2.nii.gz (x2 component) 
#                       velocity-field-x3.nii.gz (x3 component)




################################################################
# This script is part of the C++ software
#                        ---  CLAIRE  ---
# For details see https://github.com/andreasmang/claire
################################################################
