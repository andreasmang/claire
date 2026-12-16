# CLAIRE: Installation and Requirements

## Installation Overview (Quick Guide)<a name="installation"></a>

In this section, we provide a minimal installation guide. We provide a make environment to download and install the dependencies using generic settings that have worked on most of our systems. If this brief installation guide does not work for you, please consult the [detailed installation guide](#verboseinstall) below.

### One Shot <a name="oneshot"></a>

To use the default settings to build dependencies and CLAIRE itself do the following:

```bash
cd deps
make GPU_VERSION=80
source env_source.sh
cd ..
make -j 8 GPU_VERSION=80
./bin/claire --synthetic 0
```

Set `GPU_VERSION` to the compute capability of your GPU without the dot, for example 70 for V100, 80 for A100, 89 for L40S, or 90 for H100 and H200 (see [NVIDIA's list](https://developer.nvidia.com/cuda-gpus)). If you leave it out, PETSc's configure detects the GPU itself and therefore has to run on a node with a GPU. On clusters that use Slurm, start the binaries with `srun` (see [Executing CLAIRE](#execclaire)).

Tested GPUs (12/2026, v0.09b to v0.09g, CUDA 12.9, GCC 12.4, OpenMPI 4.1.8; the dependencies, the build and `make test` as described here, from a fresh clone; v0.09e to v0.09g with PnetCDF and `pyclaire`, so that `make test` also checks NetCDF files and the Python bindings): V100 (`GPU_VERSION=70`), T4 (75), A100 (80), RTX A5000 (86), L40S (89), H200 (90) and RTX PRO 6000 Blackwell (120). The example registration of doc/data gave the same result on all of them. For the V100 (and older GPUs), a future CUDA release will not compile anymore (CUDA 12.9 announces it; the build silences this note); with CUDA 12.9 the build works.

The environment variables need to be sourced every time you log out of your computer or start a new bash (`source env_source.sh`). As an alternative, you can add the content of `env_source.sh` (for example) to your `.bashrc` or `.bash_profile`.

### Container (Docker, Apptainer) <a name="container"></a>

Instead of building the dependencies and CLAIRE, you can use the container image of CLAIRE, with Docker or with Apptainer (or Singularity, which most clusters provide). The image contains `claire`, `claire-tools`, `claire-test` and `claire-benchmark` with CUDA 12.9, Open MPI 4.1.8 (CUDA-aware), PETSc 3.21, nifticlib, PnetCDF (NetCDF files, `--format netcdf`) and `pyclaire` (Python, with NumPy and nibabel; [Running CLAIRE](README-RUNME.md#python)), built for the GPUs with compute capability 7.0 to 12.0 (V100, T4, A100, RTX A5000 and A6000, L40S, H100 and H200, B200, RTX PRO 6000 Blackwell), and the example images in `/opt/claire/data`. It needs an NVIDIA driver 535 or newer, and for Docker the [NVIDIA Container Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/install-guide.html). Download it from GitHub's container registry, without an account (2.6 GB; with Apptainer about 2 minutes, which includes converting it into the file `claire.sif`):

```bash
apptainer pull claire.sif docker://ghcr.io/scopagroup/claire:latest   # Apptainer (on a cluster: in a job, not on a login node)
docker pull ghcr.io/scopagroup/claire:latest                          # Docker
```

`latest` is the newest release; for a given release, give its version, e.g., `ghcr.io/scopagroup/claire:v0.09f` (from v0.09f on), so that a registration can be repeated later with the same code. GitHub Actions builds the image of each release from its source ([container.yml](https://github.com/scopagroup/claire/blob/gpu/.github/workflows/container.yml)).

To build the image yourself (e.g., from a changed source), use [container/Dockerfile](https://github.com/scopagroup/claire/blob/gpu/container/Dockerfile) (Docker) or [container/claire.def](https://github.com/scopagroup/claire/blob/gpu/container/claire.def) (Apptainer), from the root of the repository; no GPU is needed (about 15 minutes with 32 cores, 2.4 GB):

```bash
docker build -f container/Dockerfile -t claire .     # Docker
apptainer build claire.sif container/claire.def      # Apptainer (on a cluster: in a job, not on a login node)
```

For fewer GPU types (a shorter build), give their compute capabilities: `docker build --build-arg GPU_VERSION=80,90 ...`, or for Apptainer, change `GPU_VERSION` in [container/build.sh](https://github.com/scopagroup/claire/blob/gpu/container/build.sh). Then run the programs in the container (with an image you built with Docker, `claire` in place of `ghcr.io/scopagroup/claire:latest`):

```bash
# Docker: the current folder is the working folder /data of the container
docker run --rm --gpus all -v "$PWD":/data --user "$(id -u):$(id -g)" ghcr.io/scopagroup/claire:latest \
    claire -mr brain01.nii.gz -mt brain02.nii.gz -x out/ --save deformed-template
docker run --rm --gpus all --shm-size=1g ghcr.io/scopagroup/claire:latest \
    mpirun -n 2 claire --synthetic 0 --grid-size 256                                               # 2 GPUs

# Apptainer on a workstation (the current folder and your home folder are available in the container)
apptainer exec --nv claire.sif claire -mr brain01.nii.gz -mt brain02.nii.gz -x out/ --save deformed-template
apptainer exec --nv claire.sif mpirun -n 2 claire --synthetic 0 --grid-size 256                   # 2 GPUs

# Apptainer with Slurm: start the programs with srun --mpi=pmi2, also on one GPU (one task per GPU);
# -c 8: 8 CPU cores for the task, on which it compresses the .nii.gz outputs
srun -n 1 -c 8 --mpi=pmi2 apptainer exec --nv claire.sif claire -mr brain01.nii.gz -mt brain02.nii.gz -x out/
srun -n 4 --mpi=pmi2 apptainer exec --nv claire.sif claire --synthetic 0 --grid-size 512           # 4 GPUs
```

With Slurm, a program started directly in a batch script, or with `srun` without `--mpi=pmi2`, stops when Open MPI starts ("The application appears to have been direct launched using srun, but OMPI was not built with SLURM's PMI support"); `--mpi=pmix` does not work with the Open MPI of the image if Slurm uses PMIx 5. With `--mpi=pmi2`, an error that stops the programs with `MPI_Abort` (e.g., out of GPU memory, which can happen on one task only) ends the job step with exit code 143 instead of 1, as PMI2 passes no exit code for an abort. Folders outside your home folder and the current folder may have to be made available with `-B`, e.g. `apptainer exec --nv -B /scratch claire.sif ...`. To check the image on your GPU, run the tests of the solver, e.g. `apptainer exec --nv claire.sif claire-test registration` (exit code 0: passed; more in [Running CLAIRE](README-RUNME.md#testing)).

Tested (12/2026): the image of v0.09g, published by GitHub Actions and pulled from ghcr.io with Apptainer, on V100, T4, A100, RTX A5000, L40S, H200 and RTX PRO 6000 Blackwell GPUs with Slurm (`srun --mpi=pmi2`): the example registration, with the same result as the native build, the unit tests and the command line tests; on 2 RTX A5000 GPUs also with `srun --mpi=pmi2 -n 2`, with `mpirun -n 2` in the container and without Slurm, as on a workstation, and the `pyclaire` test and [pyclaire01.py](examples/pyclaire01.py) on 1 and 2 GPUs. Apptainer runs the same image that Docker pulls, but we have not run Docker itself on a GPU. The image of v0.09f passed the same tests except 3 tests of a file that cannot be written, which ended with exit code 143 instead of 1 (fixed in v0.09g, see the [news](README-NEWS.md)).

### Step by Step  <a name="stepbystep"></a>

Next, we go over the steps outlined above step by step. Again, more details are provided [below](#verboseinstall).

#### Step 1) Installing Dependencies

To install the dependencies (the PETSc and NIFTI libraries) go to the top level directory of CLAIRE in your command window and execute the following commands within your command window:

```bash
cd deps
make GPU_VERSION=80
```

This makefile downloads and compiles the dependencies for CLAIRE (replace 80 by the compute capability of your GPU; see [One Shot](#oneshot)). To add these dependencies to your environment type the following into your command line and press return:

```bash
source env_source.sh
```

Notice that the enviroment variables need to be sourced every time you log out of your computer or start a new bash. As an alternative, you can add the content of `env_source.sh` to your `.bashrc` or `bash_profile`.


#### Step 2) Compiling CLAIRE

Assuming that you are in the top level directory of CLAIRE, all you need to do is to type

```bash
make -j 8 GPU_VERSION=80
```

#### Step 3) Executing CLAIRE

If you would like to verify if CLAIRE has been installed correctly run the following command in your command window:

```bash
./bin/claire --synthetic 0
```

Additional examples for executing CLAIRE are described in [doc/README-RUNME.md](README-RUNME.md).


## Detailed Installation Guide <a name="verboseinstall"></a>

In this section we provide a more detailed description of the installation process to help users with troubleshooting. The following table lists system configurations on which we have successfully installed CLAIRE.

|Test   | Compiler  | MPI            | CUDA | PETSc  | CPU    | GPU   | System       |
|---    |---------- |-----           |------|------- |---     |---    |---           |
|v0.09c to v0.09g (12/2026)| GCC 12.4  | OpenMPI 4.1.8  | 12.9 | 3.21.0 | x86_64 | GV100, TU104, GA100, GA102, AD102, GH100, GB202 (V100, T4, A100, RTX A5000, L40S, H200, RTX PRO 6000 Blackwell) | Rocky Linux 9.6 (Tufts HPC) |
|11/2026| GCC 12.4  | OpenMPI 4.1.8  | 12.9 | 3.21.0 | x86_64 | GA100 | Rocky Linux 9.6 (Tufts HPC) |
|b5213fa| GCC 9.3   | OpenMPI 4.0.3  | 11.0 | 3.14.2 | x86_64 | GA102 | Ubuntu 20.04 |
|6f40316| GCC 9.3   | OpenMPI 4.0.3  | 11.1 | 3.14.2 | x86_64 | GK110 | Ubuntu 20.04 |
|4967052| GCC 8.4   | OpenMPI 1.10.2 | 10.1 | 3.12.4 | x86_64 | GK110 | Ubuntu 16.04 |
|4967052| GCC 5.4.0 | OpenMPI 1.10.2 | 10.0 | 3.12.4 | x86_64 | GM200 | Ubuntu 16.04 |
|4967052| GCC 7.4   | OpenMPI 4.0.1  | 10.1 | 3.12.4 | x86_64 | GP100 | Ubuntu 16.04 |
|4967052| GCC 4.8.5 | OpenMPI 3.1.6  | 10.2 | 3.12.4 | Power9 | GV100 | CentOS 7.8   |
|4967052| XLC 16.1  | Spectrum 10.3  | 10.2 | 3.12.4 | Power9 | GV100 | RHEL 7.8     |


### Requirements <a name="requirements"></a>

The minimal requirements for compiling CLAIRE on your system are:

* MPI (Open MPI; MVAPICH; Intel MPI; ...; required by [PETSc](https://www.mcs.anl.gov/petsc), and CLAIRE)
* cmake (see [https://cmake.org](https://cmake.org); required by niftilib)
* python (see [https://www.python.org](https://www.python.org); required by [PETSc](https://www.mcs.anl.gov/petsc) and the optional pyclaire bindings)
* zlib (see [https://www.zlib.net](https://www.zlib.net); required by niftilib)
* CUDA-API

Make sure that the standard *wrappers* for `mpicc`, `mpicxx`, and `nvcc` are available on your system (either by loading the appropriate modules and/or by setting up the appropriate `PATH` and `LD_LIBRARY_PATH` definitions). The compilation has been tested with Open MPI, MVAPICH, and Intel MPI.

Version compatibility:

* The compiler behind `mpicxx` is also the host compiler for `nvcc`, so your CUDA version must support it. For example, CUDA 12.9 supports GCC up to version 14.
* CUDA 11 and newer require PETSc 3.14 or newer. The dependency makefile builds PETSc 3.21.0 by default, which we have tested with CUDA 12.9 (see the table above).



### Dependencies <a name="dependencies"></a>


#### Required Dependencies and Compatibility

The compiler needs `C++11` support. The GPU version of CLAIRE requires the following libraries to be installed on your system:

* MPI (with GPU support (CUDA-aware MPI) for multi-GPU multi-node)
* PETSc with CUDA support (see [https://www.mcs.anl.gov/petsc](https://www.mcs.anl.gov/petsc))
* niftilib (see [https://sourceforge.net/projects/niftilib/files/nifticlib](https://sourceforge.net/projects/niftilib/files/nifticlib))
* zlib (see [http://zlib.net](http://zlib.net))
* optional: PnetCDF, for NetCDF files (see [https://parallel-netcdf.github.io](https://parallel-netcdf.github.io))

We provide functionality to build PETSc, niftilib, and zlip on your system (see next section).


#### Step 1: Downloading and Installing Dependencies

To download and compile the libraries we provide a `makefile` (see [deps/makefile](https://github.com/scopagroup/claire/blob/gpu/deps/makefile)). Simply run `make` with this script in your command window to download *tarball* files of the libraries identified above.

```bash
cd deps
make
```

The *compressed* tarball files (i.e, `LIBRARY-NAME.tar.gz`) should remain located in or be added to the [deps](https://github.com/scopagroup/claire/tree/gpu/deps) folder. Make sure that all libraries are downloaded (the progress bar of `wget` should be full). To view the urls for the libraries you can take a look at the [deps/makefile](https://github.com/scopagroup/claire/blob/gpu/deps/makefile). We provide additional information about these libraries [below](#depsinf). This also includes links to versions for these libraries that we have used to compile the GPU version of CLAIRE before.

The [makefile](https://github.com/scopagroup/claire/blob/gpu/deps/makefile) has some optional parameters to configure the build. The parameters can be set by `make PARAMETER=value`. Multiple parameter-value pairs can be passed to the make command. The [makefile](https://github.com/scopagroup/claire/blob/gpu/deps/makefile) to compile the dependencies has the following parameters.

| PARAMETER       | Description                                           | Default | Valid Values  |
| --------------- | ----------------------------------------------------- | ------- | ------        |
| BUILD_PETSC     | PETSc version to download and compile; `no` for none  | 3.21.0  | PETSc Version |
| BUILD_NIFTI     | Download and build `niftilib`                         | yes     | yes, no       |
| BUILD_PNETCDF   | Download and build PnetCDF 1.15.1 (parallel input and output of NetCDF files, `*.nc`; build CLAIRE with `WITH_PNETCDF=yes`); needs `m4` | no | yes, no |
| GPU_VERSION     | compute capability of the GPU, passed to PETSc as `--with-cuda-arch`; if empty, PETSc detects the GPU (configure must then run on a GPU node) | | e.g. 70, 80, 89, 90; several: 70,80,90 |
| CUDA_DIR        | CUDA toolkit directory                                | `$CUDA_HOME`, else derived from `nvcc` | directory |
| WITH_BATCH      | Option to build petsc on a batch system, e.g. slurm   | no      | yes, no       |
| WITH_CUDA_MPI   | MPI is CUDA-aware; with `no`, `env_source.sh` sets the PETSc runtime option `-use_gpu_aware_mpi 0` (via `PETSC_OPTIONS`) | yes     | yes, no       |
| CC              | Path to C compiler                                    | mpicc   | file path     |
| CXX             | Path to CXX compiler                                  | mpicxx  | file path     |
| NVCC            | Path to CUDA compiler                                 | nvcc    | file path     |
| WITH_PETSC_OPTS | additional PETSC compile options                      |         |               |

The libraries will be extracted and build in the `deps/lib` subfolder.

For the GPU build, the makefile gives PETSc the CUDA headers and libraries explicitly instead of letting PETSc search for them. This is needed for CUDA 12.9 and newer, which no longer ship `libnvToolsExt`: PETSc then uses the header-only NVTX in `$CUDA_DIR/include/nvtx3` (available in CUDA 11 and 12). The makefile stops with an error if it cannot find the CUDA toolkit; load a CUDA module or set `CUDA_DIR`.


#### Step 2: Setting Environment Variables

Before you are able to compile and run CLAIRE you need to add *environment variables* to your system. When building the libraries a file called `env_source.sh` is created. This file should be located in the [debs](https://github.com/scopagroup/claire/tree/gpu/deps) subfolder. To add the environment variables temporarily (for the current session) to your system, do

```bash
source env_source.sh
```

To add them permanently, copy the content of `env_source.sh` to your `~/.bashrc`. Notice that `env_source.sh` defines *absolute paths*.


## Building CLAIRE <a name="buildclaire"></a>

Before you can build CLAIRE you need to

* Make sure that you have installed all *dependencies* (see prior sections).
* Make sure all paths and compilers needed in the `makefile` are available on your system, i.e. `mpicxx`, `nvcc`, and the dependencies.

To inspect all options used in the `makefile` for CLAIRE (see [makefile](https://github.com/scopagroup/claire/blob/gpu/makefile)) do (in the top level directory):

```bash
make VERBOSE=1 VVERBOSE=1 config
```

To build the code using the `make` system do (in the top level directory):

```bash
make -j 8 GPU_VERSION=80
```

Use the compute capability of your GPU for `GPU_VERSION` (see [One Shot](#oneshot)). Code built for one GPU generation runs on GPUs of the same major version only; for example, `GPU_VERSION=80` runs on A100 and L40S (8.0 and 8.9), but not on H100 (9.0). If you build in parallel using `make -j` without a number, on certain systems to many threads will be used. This will result in compilation errors; give the number of parallel jobs explicitly, e.g., `make -j 8`.

The [makefile](https://github.com/scopagroup/claire/blob/gpu/makefile) also contains optional parameters to configure the build. The parameters can be set by `make PARAMETER=value`. Multiple parameter-value pairs can be passed to the `make` command. The `makefile` to compile the dependencies has following parameters.

| PARAMETER      | Description                                           | Default | Valid Values  |
| -------------- | ----------------------------------------------------- | ------- | ------        |
| BUILD_TEST     | build the unit test applications                      | no      | yes; no       |
| BUILD_PYTHON   | build the `pyclaire` Python bindings (`lib/pyclaire.py`, `lib/_pyclaire.so`; needs SWIG and NumPy; [Python](README-RUNME.md#python)) | no | yes; no |
| BUILD_SHARED   | build CLAIRE as shared library                        | no      | yes; no       |
| WITH_NIFTI     | build with `niftilib`                                 | yes     | yes; no       |
| WITH_PNETCDF   | build with PnetCDF: NetCDF files (`*.nc`) are read and written in parallel (`--format netcdf`); `PNETCDF_DIR` from `deps/env_source.sh` | no | yes; no |
| WITH_DEBUG     | build with additional debug informations              | no      | yes; no       |
| WITH_DEVELOP   | build CLAIRE additional development informations      | no      | yes; no       |
| WITH_CUDA_MPI  | MPI is CUDA-aware: the ranks exchange their data (FFT, interpolation) in GPU memory; with `no`, through host memory (GPU build only) | yes     | yes, no       |
| BUILD_TARGET   | target CPU architecture                               | X86     | X86; POWER9   |
| GPU_VERSION    | compute capability of the GPU, e.g. 70, 80, 89, 90; a comma-separated list (70,80,90) builds for several GPU types (use the same list for the dependencies) |         | Compute Capability |
| CPP_VERSION    | C++ Standard to use                                   | c++14   | c++11; c++14  |
| LD_FLAGS       | additional flags for the linker                       |         |               |
| CXX_FLAGS      | additional flags for the C++ compiler                 |         |               |
| NVCC_FLAGS     | additional flags for the CUDA compiler                |         |               |
| MPI_DIR        | main path to the MPI include and lib directory        |         |               |
| CUDA_DIR       | main path to the CUDA include and lib directory       |         |               |
| PETSC_DIR      | main path to the PETSc include and lib directory      |         |               |
| NIFTI_DIR      | main path to the libnifti include and lib directory   |         |               |
| ZLIB_DIR       | main path to the zlib include and lib directory       |         |               |
| PYTHON_DIR     | include directories of Python and NumPy (for `BUILD_PYTHON`) | those of the `python3` in the `PATH` | |
| TEST_LAUNCH    | command that starts each unit test run of `make test`, e.g. `srun --overlap -n 1 --mpi=pmix` | | |
| VERBOSE        | if set to any value the make command is verbose       |         |               |
| VVERBOSE       | if set to any value the make command is very verbose  |         |               |

The `makefile` tracks header dependencies: after you edit a header, `make` rebuilds every file that includes it, so `make clean` is not needed. The `makefile` also keeps a cache of the build options (`make.cache`). If the options change, or if this file is removed or does not exist, the next build first does `make clean` automatically.


## Executing CLAIRE <a name="execclaire"></a>

If you would like to verify if CLAIRE has been installed correctly, run the following command in your command window:

```bash
./bin/claire --synthetic 0
```

The binaries need the libraries listed in `deps/env_source.sh`, so source it (and load the modules you built with) before you run them.

On clusters that use Slurm, do not start an MPI binary directly from an interactive `srun --pty bash` shell. Open MPI then fails at startup, for example with `srun: error: PMK_KVS_Barrier duplicate request from task 0`. Start it as its own job step instead:

```bash
srun --overlap -n 1 --mpi=pmix ./bin/claire --synthetic 0
```

`--overlap` lets the step share the resources of your interactive shell; in a batch script it is not needed. If your Slurm and MPI do not support PMIx, use `--mpi=pmi2` (`srun --mpi=list` shows the options).

Additional examples for executing CLAIRE are described in [doc/README-RUNME.md](README-RUNME.md). The unit tests are described in [doc/README-RUNME.md](README-RUNME.md#testing).


## Additional Info for Dependencies <a name="depsinf"></a>

### PETSc

* PETSc webpage: [https://petsc.org](https://petsc.org/release/)
* description: library for numerics, linear algebra, and optimization
* source code also available on gitlab: [https://gitlab.com/petsc/petsc](https://gitlab.com/petsc/petsc)
* versions that have been succesfully used by our group:
	* [petsc-lite-3.21.0.tar.gz](https://web.cels.anl.gov/projects/petsc/download/release-snapshots/petsc-lite-3.21.0.tar.gz) (with CUDA 12.9)
	* [petsc-lite-3.11.4.tar.gz](https://web.cels.anl.gov/projects/petsc/download/release-snapshots/petsc-lite-3.11.4.tar.gz)

### nifticlib

* NIFTICLIB webpage: [http://niftilib.sourceforge.net](http://niftilib.sourceforge.net)
* description: library to read and write NIFTI images
* see [https://sourceforge.net/projects/niftilib/files/nifticlib](https://sourceforge.net/projects/niftilib/files/nifticlib)
* versions that have been succesfully used by our group:
	* [nifticlib-2.0.0.tar.gz](https://sourceforge.net/projects/niftilib/files/nifticlib/nifticlib_2_0_0)

### PnetCDF

* PnetCDF webpage: [https://parallel-netcdf.github.io](https://parallel-netcdf.github.io)
* description: parallel input and output of NetCDF files (the classic formats CDF-1, CDF-2 and CDF-5); optional (`BUILD_PNETCDF=yes`, `WITH_PNETCDF=yes`)
* versions that have been succesfully used by our group:
	* [pnetcdf-1.15.1.tar.gz](https://parallel-netcdf.github.io/Release/pnetcdf-1.15.1.tar.gz) (12/2026; previously 1.12.2, with netcdf-c and HDF5, which CLAIRE does not need)



## CLAIRE on Specific Systems <a name="clairesys"></a>

### TACC's Longhorn System (03/17/21)

More information about TACC's Longhorn system can be found at [https://www.tacc.utexas.edu/systems/longhorn](https://www.tacc.utexas.edu/systems/longhorn).

Modules loaded:
```bash
1) xl/16.1.1             4) autotools/1.2   7) TACC
2) spectrum_mpi/10.3.0   5) cmake/3.16.1    8) cuda/10.2 (g)
3) git/2.24.1            6) xalt/2.10.2
```

Compilation of CLAIRE and its dependencies:

```bash
cd deps
make WITH_BATCH=yes
source deps/env_source.sh
make BUILD_TARGET=POWER9 GPU_VERSION=70
```

To test if the compilation worked check if the binaries are available in the `bin` folder. To execute CLAIRE using an interactive job do

```bash
cd bin
idev -N1 # launch an interactive session with one node
ibrun ./claire --help
ibrun ./claire --synthetic 0 --grid-size 128
```

A job submission file for TACC's Longhorn system (for multi-GPU execution) can be found in [doc/examples/longhorn_mgpu.slurm](examples/longhorn_mgpu.slurm).


### Tufts University HPC Cluster (11/2026)

More information about the Tufts HPC cluster can be found at [https://rtguides.it.tufts.edu/hpc/](https://rtguides.it.tufts.edu/hpc/). Do not build or run software on the login nodes; start an interactive session on a compute node first.

Tested on Rocky Linux 9.6 with an NVIDIA A100 80GB and the following modules (`openmpi/4.1.8-cuda` also loads `cuda/12.9.0`):
```bash
module load gcc/12.4.0 openmpi/4.1.8-cuda cmake/3.31.6
```
Do not use `gcc/15.1.0`: CUDA 12.9 does not support it as host compiler.

Compilation of CLAIRE and its dependencies (in an interactive session on a GPU node; the dependency build takes 10 to 40 minutes; 7 minutes on an A100 node with 8 cores in 12/2026):
```bash
srun -p preempt --qos=preempt -n 8 --mem=32g --gres=gpu:a100:1 -t 6:00:00 --pty bash
module load gcc/12.4.0 openmpi/4.1.8-cuda cmake/3.31.6
cd deps
make GPU_VERSION=80
source env_source.sh
cd ..
make -j 8 GPU_VERSION=80
```
With `GPU_VERSION` set, building in a CPU-only session (`-p batch`, no `--gres`) should also work, but we have not tested it. Jobs in the `preempt` partition can be preempted.

To execute CLAIRE (and the unit tests) from that session, start each run as a job step:
```bash
srun --overlap -n 1 --mpi=pmix ./bin/claire --synthetic 0 --grid-size 128
```

GPU types on the cluster and the matching `GPU_VERSION` (build the dependencies and CLAIRE for the GPU you run on):

| GPU (`--gres=gpu:<type>:1`) | GPU_VERSION | tested (v0.09g) |
| ---                         | ---         | ---             |
| `v100`                      | 70          | yes             |
| `t4`                        | 75          | yes             |
| `a100`                      | 80          | yes             |
| `rtx_a5000`                 | 86          | yes             |
| `l40`, `l40s`               | 89          | `l40s`          |
| `h100`, `h200`              | 90          | `h200`          |
| `rtx_pro_6000`              | 120         | yes             |

Several GPUs: on the `h200` nodes, all GPUs are connected by NVLink, and CLAIRE gets faster with more GPUs; on the `a100` nodes, most GPUs are connected over PCIe, and one GPU is faster than several for grids that fit into its memory ([When several GPUs pay off](README-RUNME.md#severalgpus)).



## Troubleshooting / Known Issues <a name="faq"></a>

* if MPI is not compiled with CUDA-aware options, build CLAIRE with `make WITH_CUDA_MPI=no`, and add the file `.petscrc` to the working directory with the option `-use_gpu_aware_mpi 0`, or build the dependencies with `make WITH_CUDA_MPI=no` (then `env_source.sh` sets this option)
* CUDA >= 11.0 is only supported with PETSc >= 3.14.
* Kepler GPUs work with PETSc 3.12.4  (others not tested)
* V100 (compute capability 7.0): CUDA 12.9 works; `nvcc` 12.9 notes that a future release will no longer compile for compute capability below 7.5 (the build suppresses this note with `-Wno-deprecated-gpu-targets`); stay with CUDA 12 for V100s
* Compiling PETSc with CUDA support on nodes without GPUs fails unless `GPU_VERSION` is set, because PETSc's configure otherwise detects the GPU
* PETSc's configure stops with `Unable to find cuda in default locations` or `--with-cuda-dir=... did not work`: the dependency makefile handles both (see [Step 1](#dependencies)). If you build PETSc yourself with CUDA 12.9 or newer, pass `--with-cuda-include='[$CUDA_HOME/include/nvtx3,$CUDA_HOME/include]'` and an explicit `--with-cuda-lib` list without `-lnvToolsExt` (see [deps/makefile](https://github.com/scopagroup/claire/blob/gpu/deps/makefile)), and add `-Wno-deprecated-gpu-targets` to the CUDA compiler (`--with-cudac`); otherwise newer `nvcc` versions print a warning that makes PETSc's configure checks fail
* `srun: error: PMK_KVS_Barrier duplicate request from task 0` when you start CLAIRE in an interactive Slurm session: start the binary with `srun --overlap -n 1 --mpi=pmix` (see [Executing CLAIRE](#execclaire))
* `OPAL ERROR: Unreachable in file ext3x_client.c` and "The application appears to have been direct launched using "srun", but OMPI was not built with SLURM's PMI support" when you start a binary without a launcher in a Slurm job (`sbatch`): start it with `srun --mpi=pmix` (in an interactive session `srun --overlap -n 1 --mpi=pmix`) or `mpirun`; see [doc/examples/claire-slurm.sbatch](examples/claire-slurm.sbatch)
* `error while loading shared libraries: libpetsc.so...` when you run a binary: source `deps/env_source.sh` and load the modules you built with
* the PETSc download address `ftp.mcs.anl.gov` does not have all releases; the dependency makefile downloads from `web.cels.anl.gov`
* NetCDF files (`*.nc`): build the dependencies with `make BUILD_PNETCDF=yes` (to add PnetCDF to dependencies you have built: `make pnetcdf` in `deps`, which adds `PNETCDF_DIR` to `env_source.sh`) and CLAIRE with `make WITH_PNETCDF=yes`; `claire --version` lists PnetCDF. Tested on GPUs (12/2026; [Running CLAIRE](README-RUNME.md#clairedata))
* The GPU version of CLAIRE can only be compiled in single precision (it stops with "GPU build only supports single precision" if `WITH_DOUBLE=yes`; the CPU version in the `cpu` branch can be compiled in double precision). In single precision, the H2-type norms (`h2-seminorm`, `h2-norm`) work for small regularization parameters (e.g., `--beta 1e-3` or `1e-4`, also on the NIREP images, 256x300x256), but they need considerably more Hessian matrix-vector products than the H1-type norms, and for larger parameters (e.g., the default `--beta 1e-2`) the solver stalls on large grids: the operator amplifies the round-off of the velocity, which limits how far the gradient can be reduced. The H3-type norms do not converge. Use the H1-type norms (the default) unless you need smoother velocities.
