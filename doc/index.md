---
hide:
  - navigation
  - toc
---

<div class="claire-hero" markdown>

![](figs/logo-disc.svg){ .claire-mark width="112" height="112" }

# CLAIRE

<p class="claire-tagline">Constrained Large Deformation Diffeomorphic Image Registration:
registration of 3D images on one or several GPUs</p>

[Install](README-INSTALL.md){ .md-button .md-button--primary }
[Examples](README-RUNME.md){ .md-button }
[Source code](https://github.com/scopagroup/claire){ .md-button }

</div>

CLAIRE computes a smooth, invertible deformation that maps a template image onto a reference image. The deformation is defined by a velocity field, which CLAIRE finds by solving a PDE-constrained optimization problem with a Gauss-Newton-Krylov method. CLAIRE runs on one or several GPUs (CUDA and MPI) and scales to large images on many GPUs.

<figure class="claire-figure" markdown="span">
  ![Registration of brain images with CLAIRE](figs/claire4brains.jpg)
  <figcaption>Registration of two brain images (coronal, axial and sagittal slices): the reference image m<sub>R</sub> and the template image m<sub>T</sub>, the mismatch before and after registration, and the computed deformation.</figcaption>
</figure>

## Features

<div class="grid cards" markdown>

-   :material-grid:{ .lg .middle } **Diffeomorphic**

    ---

    Smooth, invertible deformations, defined by a velocity field. The transport equations are solved with a semi-Lagrangian method.

-   :material-function-variant:{ .lg .middle } **Gauss-Newton-Krylov solver**

    ---

    Preconditioning, continuation in the regularization parameter, and scale continuation.

-   :material-expansion-card:{ .lg .middle } **One or many GPUs**

    ---

    CUDA and MPI: the same program runs on one GPU and scales to large images on many GPUs.

-   :material-tune-variant:{ .lg .middle } **Automatic regularization**

    ---

    `--beta-search` chooses the regularization parameter from a bound on the determinant of the deformation gradient.

-   :material-image-multiple:{ .lg .middle } **Images and models**

    ---

    H1, H2 or H3 (semi)norms of the velocity, a penalty on div(v), squared L2 distance or NCC. Multi-component images, masks and probability maps in NIfTI format.

-   :material-tools:{ .lg .middle } **Tools and Python**

    ---

    `claire-tools` computes deformation fields and det(grad(y)), transports images and label maps, and computes Ravens maps. [`pyclaire`](README-RUNME.md#python) registers NumPy arrays from Python, also on several GPUs.

</div>

## Quick start

=== "Build"

    You need an NVIDIA GPU with CUDA, an MPI library with C/C++ compilers (e.g., OpenMPI with GCC), CMake and make. `deps/makefile` builds PETSc and the NIfTI library.

    ```bash
    git clone https://github.com/scopagroup/claire.git
    cd claire
    cd deps && make GPU_VERSION=80 && source env_source.sh && cd ..   # PETSc, NIfTI (10 to 40 minutes)
    make -j 8 GPU_VERSION=80                                          # bin/claire, bin/claire-tools
    ```

    `GPU_VERSION` is the compute capability of your GPU without the dot, for example 70 for V100, 80 for A100, 89 for L40S and 90 for H100. Tested with CUDA 12.9 on V100, T4, A100, RTX A5000, L40S, H200 and RTX PRO 6000 Blackwell (v0.09h). Run `source deps/env_source.sh` in every new shell. More in the [installation guide](README-INSTALL.md).

    Or use the container image (Docker or Apptainer), which needs no MPI, PETSc or CUDA toolkit on your system, only an NVIDIA driver:

    ```bash
    apptainer pull claire.sif docker://ghcr.io/scopagroup/claire:latest   # or: docker pull ghcr.io/scopagroup/claire:latest
    apptainer exec --nv claire.sif claire --synthetic 0
    ```

    More in the [installation guide](README-INSTALL.md#container) (several GPUs, Slurm, Docker).

=== "Register"

    Register a synthetic problem, then two brain images, and compute the determinant of the deformation gradient from the computed velocity:

    ```bash
    ./bin/claire --synthetic 0

    mkdir -p results
    ./bin/claire --reference doc/data/brain01.nii.gz --template doc/data/brain02.nii.gz \
                 -o results/ --save velocity,deformed-template

    ./bin/claire-tools deformation-fields -o results/ --save jacobian \
                 --velocity-x1 results/velocity-field-x1.nii.gz \
                 --velocity-x2 results/velocity-field-x2.nii.gz \
                 --velocity-x3 results/velocity-field-x3.nii.gz
    ```

    `results/` then contains the velocity, the deformed template image and det(grad(y)) (`det-deformation-grad.nii.gz`); the output folder must exist. More in [Running CLAIRE](README-RUNME.md).

=== "Slurm cluster"

    Build and run on a GPU node. In an interactive session, start each program as a job step:

    ```bash
    source deps/env_source.sh
    srun --overlap -n 1 --mpi=pmix ./bin/claire --synthetic 0 --grid-size 128
    ```

    Started directly from the shell of an interactive session, Open MPI fails at startup. More in the [installation guide](README-INSTALL.md#execclaire); a batch job for several GPUs: [doc/examples/claire-slurm.sbatch](examples/claire-slurm.sbatch).

!!! info "New command line (11/2026)"

    The programs `clairetools`, `test` and `benchmark` are now called `claire-tools`, `claire-test` and `claire-benchmark`, and all options follow the GNU conventions (`--grid-size 64`). The old option names still work and print a warning; the [options page](README-OPTIONS.md) lists the old and the new names. The version before these changes (v0.08) is on the branch [`gpu-v0.08`](https://github.com/scopagroup/claire/tree/gpu-v0.08).

## The programs

| program | purpose |
| --- | --- |
| `claire` | registration |
| `claire-tools <command>` | pre- and post-processing: `deformation-fields`, `transport-image`, `transport-label-map`, `ravens-map`, `resample`, `smooth`, `convert`, ... |
| `claire-test <test>` | unit tests (built with `BUILD_TEST=yes`) |
| `claire-benchmark <benchmark>` | run times and accuracy of the solvers (`BUILD_TEST=yes`) |

`--help` shows the common options and examples, `--help-all` all options, and `claire-tools <command> --help` the options of one command.

## Citing CLAIRE

If you use CLAIRE in your research, please cite:

* A. Mang, A. Gholami, C. Davatzikos & G. Biros. *CLAIRE: A distributed-memory solver for constrained large deformation diffeomorphic image registration*. SIAM Journal on Scientific Computing 41(5):C548–C584, 2019 [[arXiv](https://arxiv.org/abs/1808.04487), [SISC](https://doi.org/10.1137/18M1207818)].
* M. Brunn, N. Himthani, G. Biros, M. Mehl & A. Mang. *CLAIRE: Constrained Large Deformation Diffeomorphic Image Registration on Parallel Computing Architectures*. Journal of Open Source Software 6(61):3038, 2021 [[JOSS](https://doi.org/10.21105/joss.03038)].
* A. Mang. *CLAIRE: Scalable GPU-Accelerated Algorithms for Diffeomorphic Image Registration in 3D*. In S. Foucart & S. Wojtowytsch (eds.), Explorations in the Mathematics of Data Science, Applied and Numerical Harmonic Analysis, pp. 167–215, Springer, Cham, 2024 [[arXiv](https://arxiv.org/abs/2401.17493), [Springer](https://doi.org/10.1007/978-3-031-66497-7_8)].

The BibTeX entries and the papers on the algorithms and the GPU implementation are in [Publications](README-REFERENCES.md).

## Contact

Please report bugs and request features on [GitHub](https://github.com/scopagroup/claire/issues). For questions and feedback, write to Andreas Mang ([andreas.mang@tufts.edu](mailto:andreas.mang@tufts.edu)). Contributions are welcome; see [Contributing](CONTRIBUTING.md).

Contributors: George Biros, Malte Brunn, Amir Gholami, James Herring, Naveen Himthani, Andreas Mang and Miriam Schulte.
