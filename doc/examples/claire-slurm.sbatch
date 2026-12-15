#!/bin/bash
#SBATCH -J claire
#SBATCH -p gpu               # a partition with GPUs (Tufts HPC: gpu)
#SBATCH -N 1
#SBATCH -n 2                 # MPI tasks: one per GPU
#SBATCH -c 8                 # CPU cores per task: the first task compresses the .nii.gz outputs on them
#SBATCH --gres=gpu:2         # GPUs per node (a type, if your cluster needs one: --gres=gpu:a100:2)
#SBATCH --mem=32g
#SBATCH -t 00:30:00
#SBATCH -o claire-%j.out
# Batch job for CLAIRE on a cluster with Slurm: registration of the example brain images
# (doc/data) on 2 GPUs of one node. Submit it from the top folder of CLAIRE:
#   sbatch doc/examples/claire-slurm.sbatch
# Adapt the partition, the GPU type and the modules to your cluster; build CLAIRE for the GPU
# you run on (GPU_VERSION). The modules below are those of the Tufts HPC cluster, with which
# CLAIRE and its dependencies were built (see doc/README-INSTALL.md).
module load gcc/12.4.0 openmpi/4.1.8-cuda
source deps/env_source.sh

# srun starts the MPI tasks of the job (-n above); with PMIx (srun --mpi=list shows the options);
# -c: the cores per task (some Slurm versions do not pass #SBATCH -c on to srun)
mkdir -p results
srun -c "$SLURM_CPUS_PER_TASK" --mpi=pmix ./bin/claire --reference doc/data/brain01.nii.gz --template doc/data/brain02.nii.gz \
     -o results/ --save velocity,deformed-template

################################################################
# This script is part of the C++ software
#                        ---  CLAIRE  ---
# For details see https://github.com/scopagroup/claire
################################################################
