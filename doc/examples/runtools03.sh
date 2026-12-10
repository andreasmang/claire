#!/bin/bash

# In this script we show how to convert a dataset from *.nii.gz to
# PNETCDF data (for parallel IO; important in large-scale applications).
# Notice that the output file will be stored with the same file name
# and in the same folder where the input file is located (i.e., for
# example $datdir/brain.nii.gz is converted to $datdir/brain.nc).
# This needs a build with PnetCDF (make WITH_PNETCDF=yes; not tested on
# GPUs); otherwise claire-tools stops with exit code 2.




# define directory for binary (relative path)
bindir=../../bin

# MPI launcher, one MPI task per GPU: mpirun, or srun in a Slurm job, e.g.
# LAUNCH="srun --mpi=pmix -n 1" ./runtools03.sh (interactive session: add --overlap)
LAUNCH=${LAUNCH:-mpirun -np 1}

# define directory for data (relative path)
datdir=../data

# execute claire with default settings
$LAUNCH $bindir/claire-tools convert --input $datdir/brain01.nii.gz --format netcdf

#### commands explained
# > $bindir/claire-tools --- name of the binary 
# > convert              --- command: convert the input image
# > --input <file>       --- name of input file (nii.gz data in our case)
# > --format netcdf      --- the format to convert to (NETCDF)




################################################################
# This script is part of the C++ software
#                        ---  CLAIRE  ---
# For details see https://github.com/andreasmang/claire
################################################################
