# CLAIRE

[![tests](https://github.com/scopagroup/claire/actions/workflows/option-table.yml/badge.svg)](https://github.com/scopagroup/claire/actions/workflows/option-table.yml)
[![DOI](https://img.shields.io/badge/DOI-10.1137%2F18M1207818-blue)](https://doi.org/10.1137/18M1207818)
[![JOSS](https://joss.theoj.org/papers/d4af0a15946fd2161935be018820243b/status.svg)](https://joss.theoj.org/papers/d4af0a15946fd2161935be018820243b)
[![DOI](https://img.shields.io/badge/DOI-10.1007%2F978--3--031--66497--7__8-blue)](https://doi.org/10.1007/978-3-031-66497-7_8)
[![license](https://img.shields.io/badge/license-GPL-blue)](LICENSE)

**CLAIRE** (*Constrained Large Deformation Diffeomorphic Image Registration*) registers 3D images. It computes a smooth, invertible deformation that maps a template image onto a reference image. The deformation is defined by a velocity field, which CLAIRE finds by solving a PDE-constrained optimization problem with a Gauss-Newton-Krylov method. CLAIRE runs on one or several GPUs (CUDA and MPI) and scales to large images on many GPUs.

<p align="center">
<img src="doc/figs/claire4brains.jpg" alt="Registration of brain images with CLAIRE" width="800"/>
</p>

## Features

* Diffeomorphic registration; the transport equations are solved with a semi-Lagrangian method.
* Gauss-Newton-Krylov solver with preconditioning, continuation in the regularization parameter, and scale continuation; the regularization parameter can be chosen automatically from a bound on the determinant of the deformation gradient (`--beta-search`).
* Regularization by H1, H2 or H3 (semi)norms of the velocity; by default H1 with a penalty on div(v).
* Distance measures: squared L2 distance, normalized cross correlation (NCC).
* Vector-valued (multi-component) images, masks, probability maps.
* Images in NIfTI format (`*.nii`, `*.nii.gz`, `*.hdr`); NetCDF (`*.nc`, read and written in parallel) with PnetCDF.
* `claire-tools` for pre- and post-processing: deformation fields and det(grad(y)), transport of images and label maps, Ravens maps, resampling, smoothing, conversion.
* Python: `pyclaire.register(reference, template, beta=1e-2)` registers NumPy arrays, also on several GPUs ([Running CLAIRE](doc/README-RUNME.md#python)).

## Quick start

You need an NVIDIA GPU with CUDA, an MPI library with C/C++ compilers (e.g., OpenMPI with GCC), CMake and make. The dependencies (PETSc and the NIfTI library) are built by `deps/makefile`.

```bash
git clone https://github.com/scopagroup/claire.git
cd claire
cd deps && make GPU_VERSION=80 && source env_source.sh && cd ..   # PETSc, NIfTI (10 to 40 minutes)
make -j 8 GPU_VERSION=80                                          # bin/claire, bin/claire-tools
```

`GPU_VERSION` is the compute capability of your GPU without the dot, for example 70 for V100, 80 for A100, 89 for L40S and 90 for H100. Tested with CUDA 12.9 on V100, T4, A100, RTX A5000, L40S, H200 and RTX PRO 6000 Blackwell (v0.09f). Run `source deps/env_source.sh` in every new shell. On clusters with Slurm, build and run on a GPU node and start the programs with `srun` (see the [installation guide](doc/README-INSTALL.md); a batch job for several GPUs: [doc/examples/claire-slurm.sbatch](doc/examples/claire-slurm.sbatch)).

Or use the container image (Docker or Apptainer), which needs no MPI, PETSc or CUDA toolkit on your system, only an NVIDIA driver:

```bash
apptainer pull claire.sif docker://ghcr.io/scopagroup/claire:latest   # or: docker pull ghcr.io/scopagroup/claire:latest
apptainer exec --nv claire.sif claire --synthetic 0
```

More in the [installation guide](doc/README-INSTALL.md#container) (several GPUs, Slurm, Docker).

Register a synthetic problem, then two brain images (in [doc/data](doc/data)), and compute the determinant of the deformation gradient from the computed velocity:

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

`results/` then contains the velocity (`velocity-field-x1.nii.gz`, ...), the deformed template image (`deformed-template-image.nii.gz`) and det(grad(y)) (`det-deformation-grad.nii.gz`); with `--verbosity 2`, `claire` also writes a summary of the registration (`registration_results_metrics.csv`). The output folder must exist (`claire` and `claire-tools` do not create it). More examples are in [doc/README-RUNME.md](doc/README-RUNME.md) and [doc/examples](doc/examples).

## The programs

| program | purpose | example |
| --- | --- | --- |
| `claire` | registration | `claire -r ref.nii.gz -t template.nii.gz -o out/ --save velocity` |
| `claire-tools <command>` | pre- and post-processing: `deformation-fields`, `transport-image`, `transport-label-map`, `ravens-map`, `resample`, `smooth`, `convert`, ... | `claire-tools transport-image --input image.nii.gz --velocity-x1 ... --output-file out.nii.gz` |
| `claire-test <test>` | unit tests (built with `BUILD_TEST=yes`) | `claire-test regularization` |
| `claire-benchmark <benchmark>` | run times and accuracy of the solvers (`BUILD_TEST=yes`) | `claire-benchmark forward` |

* `--help` shows the common options, `--help-all` all options, and `claire-tools <command> --help` the options of one command; `--version` shows the version and the build configuration.
* Options follow the GNU conventions (`--grid-size 64`, `--grid-size=64`, a few short forms such as `-o`). `--print-config` writes the settings of a run to a file that `--config <file>` reads.
* Exit codes: 0 success, 1 failure while running, 2 invalid command line, 3 the solver did not converge.
* The options were renamed in 11/2026; the old names (`-mr`, `-x`, `-velocity`, ...) still work and print a warning. [doc/README-OPTIONS.md](doc/README-OPTIONS.md) lists all old and new names. The version before these changes (v0.08) is on the branch [`gpu-v0.08`](https://github.com/scopagroup/claire/tree/gpu-v0.08).

## Limitations

* The GPU version uses single precision. H2- and H3-type regularization norms are less accurate in single precision; the H3-norm is not available on the GPU.
* The incompressible model (`--regularization h1-seminorm-stokes`) and grid continuation (`--grid-continuation`) are not available on the GPU; `claire` rejects them with exit code 2.
* The input images must be affinely preregistered (the same grid). CLAIRE registers the voxel grids and ignores the geometry in the NIfTI headers (voxel size, orientation); the outputs get the header of the reference image. It reads 3D images with integer or real values, one volume per file (several components: repeat `--reference` and `--template`).
* The CPU version is in the `cpu` branch; it works, but new features are only added to the GPU version.

## Testing

```bash
make -j 8 GPU_VERSION=80 BUILD_TEST=yes test     # unit tests and command line tests (needs a GPU)
make test-options CXX=c++                        # command line option table (any C++ compiler)
```

The option table test also runs on GitHub for every push and pull request. See [doc/README-RUNME.md](doc/README-RUNME.md#testing) for the tests and how to run them on Slurm clusters.

## Documentation

The documentation is also on the website [scopagroup.github.io/claire](https://scopagroup.github.io/claire/), with search.

| | |
| --- | --- |
| [Installation](doc/README-INSTALL.md) | requirements, dependencies, building, specific systems, known issues |
| [Running CLAIRE](doc/README-RUNME.md) | examples for `claire` and `claire-tools`, HPC systems, tests and benchmarks |
| [Options](doc/README-OPTIONS.md) | the command line conventions; old and new option names |
| [News](doc/README-NEWS.md) | changes and updates |
| [References](doc/README-REFERENCES.md) | publications about CLAIRE and its algorithms |
| [Contributing](doc/CONTRIBUTING.md) | bug reports, feature requests, pull requests, coding conventions |

The NIREP data used to test CLAIRE are available at [github.com/andreasmang/nirep](https://github.com/andreasmang/nirep).

## Citing CLAIRE

If you use CLAIRE in your research, please cite:

* A. Mang, A. Gholami, C. Davatzikos & G. Biros. *CLAIRE: A distributed-memory solver for constrained large deformation diffeomorphic image registration*. SIAM Journal on Scientific Computing 41(5):C548–C584, 2019 [[arXiv](https://arxiv.org/abs/1808.04487), [SISC](https://doi.org/10.1137/18M1207818)].
* M. Brunn, N. Himthani, G. Biros, M. Mehl & A. Mang. *CLAIRE: Constrained Large Deformation Diffeomorphic Image Registration on Parallel Computing Architectures*. Journal of Open Source Software 6(61):3038, 2021 [[JOSS](https://doi.org/10.21105/joss.03038)].
* A. Mang. *CLAIRE: Scalable GPU-Accelerated Algorithms for Diffeomorphic Image Registration in 3D*. In S. Foucart & S. Wojtowytsch (eds.), Explorations in the Mathematics of Data Science, Applied and Numerical Harmonic Analysis, pp. 167–215, Springer, Cham, 2024 [[arXiv](https://arxiv.org/abs/2401.17493), [Springer](https://doi.org/10.1007/978-3-031-66497-7_8)].

```bibtex
@article{mang2019:claire,
  author  = {A. Mang and A. Gholami and C. Davatzikos and G. Biros},
  title   = {{CLAIRE}: A distributed-memory solver for constrained large deformation diffeomorphic image registration},
  journal = {SIAM Journal on Scientific Computing},
  volume  = {41},
  number  = {5},
  pages   = {C548--C584},
  year    = {2019},
  doi     = {10.1137/18M1207818}
}

@article{brunn2021:claire,
  author  = {M. Brunn and N. Himthani and G. Biros and M. Mehl and A. Mang},
  title   = {{CLAIRE}: Constrained large deformation diffeomorphic image registration on parallel computing architectures},
  journal = {Journal of Open Source Software},
  volume  = {6},
  number  = {61},
  pages   = {3038},
  year    = {2021},
  doi     = {10.21105/joss.03038}
}

@incollection{mang2024:claire,
  author    = {A. Mang},
  title     = {{CLAIRE}: Scalable {GPU}-accelerated algorithms for diffeomorphic image registration in {3D}},
  booktitle = {Explorations in the Mathematics of Data Science},
  editor    = {S. Foucart and S. Wojtowytsch},
  series    = {Applied and Numerical Harmonic Analysis},
  publisher = {Springer Nature Switzerland},
  address   = {Cham},
  pages     = {167--215},
  year      = {2024},
  doi       = {10.1007/978-3-031-66497-7_8}
}
```

Papers on the GPU implementation and the algorithms are listed in [doc/README-REFERENCES.md](doc/README-REFERENCES.md).

## Contact

Please report bugs and request features on [GitHub](https://github.com/scopagroup/claire/issues). For questions and feedback, write to Andreas Mang ([andreas.mang@tufts.edu](mailto:andreas.mang@tufts.edu)). Contributions are welcome; see [doc/CONTRIBUTING.md](doc/CONTRIBUTING.md) and the [code of conduct](doc/CODE_OF_CONDUCT.md).

## Contributors

George Biros, Malte Brunn, Amir Gholami, James Herring, Naveen Himthani, Andreas Mang and Miriam Schulte.

## License

CLAIRE is free software under the GNU General Public License; see [LICENSE](LICENSE).
