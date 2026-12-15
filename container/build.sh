#!/bin/bash
# Builds CLAIRE in a container image; run by container/Dockerfile and container/claire.def.
#
#   build.sh build    in nvidia/cuda:<version>-devel-<os>, with the sources in /opt/claire/src:
#                     Open MPI (CUDA-aware), PETSc, nifticlib, PnetCDF and CLAIRE (with pyclaire) for the
#                     GPU types in GPU_VERSION; installs them in /opt/openmpi, /opt/claire/bin,
#                     /opt/claire/lib (libclaire.so, pyclaire) and /opt/claire/deps/lib
#   build.sh runtime  in nvidia/cuda:<version>-runtime-<os>, after /opt was copied from the
#                     build stage: the system libraries the programs need
#
# The same versions as the tested installation (doc/README-INSTALL.md): GCC 12, Open MPI 4.1.8
# (CUDA-aware), PETSc 3.21.0, nifticlib 2.0.0 and PnetCDF 1.15.1 (deps/makefile).
set -euo pipefail

# compute capabilities: V100 (70), T4 (75), A100 (80), RTX A5000 and A6000 (86), L40S (89),
# H100 and H200 (90), B200 (100), RTX PRO 6000 Blackwell (120)
GPU_VERSION=${GPU_VERSION:-70,75,80,86,89,90,100,120}
OPENMPI_VERSION=4.1.8
JOBS=${JOBS:-$(nproc)}
export DEBIAN_FRONTEND=noninteractive

case "${1:-}" in
build)
  # the environment of the image is not set in every builder (e.g., %post of Apptainer)
  export PATH=/usr/local/cuda/bin:$PATH CUDA_HOME=/usr/local/cuda LD_LIBRARY_PATH=${LD_LIBRARY_PATH:-}
  apt-get update
  apt-get install -y --no-install-recommends gcc-12 g++-12 make cmake m4 python3 python3-dev python3-numpy swig wget ca-certificates bzip2 zlib1g-dev \
      libpmi2-0-dev
  rm -rf /var/lib/apt/lists/*

  # Open MPI with CUDA (the ranks exchange data in GPU memory; WITH_CUDA_MPI=yes) and Slurm's
  # PMI-2 (srun --mpi=pmi2 starts the tasks; its protocol, unlike that of PMIx, works with any
  # version of Slurm); hwloc, libevent and PMIx built with it
  cd /tmp
  wget -q https://download.open-mpi.org/release/open-mpi/v${OPENMPI_VERSION%.*}/openmpi-$OPENMPI_VERSION.tar.bz2
  tar -xjf openmpi-$OPENMPI_VERSION.tar.bz2
  cd openmpi-$OPENMPI_VERSION
  ./configure --prefix=/opt/openmpi CC=gcc-12 CXX=g++-12 --with-cuda=/usr/local/cuda \
      --with-pmi=/usr --with-pmi-libdir=/usr/lib/$(gcc-12 -print-multiarch) \
      --disable-mpi-fortran --with-hwloc=internal --with-libevent=internal --with-pmix=internal > /tmp/openmpi-configure.log
  make -j "$JOBS" > /tmp/openmpi-make.log
  make install > /dev/null
  ls /opt/openmpi/lib/openmpi/mca_pmix_s2.so > /dev/null   # PMI-2 support was built
  cd /tmp && rm -rf openmpi-$OPENMPI_VERSION openmpi-$OPENMPI_VERSION.tar.bz2
  export PATH=/opt/openmpi/bin:$PATH

  # PETSc, nifticlib and PnetCDF (without a GPU: GPU_VERSION is given, so PETSc does not detect it)
  cd /opt/claire/src/deps
  make GPU_VERSION="$GPU_VERSION" BUILD_DIR=/opt/claire/deps BUILD_PNETCDF=yes
  source env_source.sh
  rm -rf /opt/claire/deps/src /opt/claire/src/deps/*.tar.gz

  # CLAIRE, with the unit tests (claire-test) and pyclaire (BUILD_PYTHON: the programs and
  # pyclaire use lib/libclaire.so, found through LD_LIBRARY_PATH in the image)
  cd /opt/claire/src
  make -j "$JOBS" GPU_VERSION="$GPU_VERSION" BUILD_TEST=yes WITH_PNETCDF=yes BUILD_PYTHON=yes
  mkdir -p /opt/claire/bin /opt/claire/lib
  cp bin/claire bin/claire-tools bin/claire-test bin/claire-benchmark /opt/claire/bin/
  cp lib/libclaire.so lib/_pyclaire.so lib/pyclaire.py /opt/claire/lib/
  ;;
runtime)
  # libpmi2-0: srun --mpi=pmi2; openssh-client: mpirun starts only if it finds ssh (also on one node);
  # python3-numpy: pyclaire (the same NumPy as in the build stage); python3-nibabel: NIfTI files in
  # Python (doc/examples/pyclaire01.py)
  apt-get update
  apt-get install -y --no-install-recommends libgomp1 libpmi2-0 openssh-client python3 python3-numpy python3-nibabel
  rm -rf /var/lib/apt/lists/*
  ;;
*)
  echo "usage: build.sh build|runtime" >&2
  exit 2
  ;;
esac
