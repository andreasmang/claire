# CLAIRE: Command Line Options (old and new names)

CLAIRE's programs follow the GNU conventions for command line options:

* long options start with `--` and use lower case words separated by `-` (`--grid-size 64` or `--grid-size=64`); a few common options also have a one-letter short form (`-o`, `-r`, `-t`, `-v`)
* flags take no value; every flag `--name` also has the form `--no-name`, which turns it off (e.g., a flag set in a config file)
* lists are comma separated (`--save velocity,jacobian`); options that take a list add to it, `--save none` clears it; grid sizes use `x` (`--grid-size 64x64x32`)
* `--` ends the options
* `-h`/`--help` shows the common options (with examples), `--help-all` all options and their old names, `--version` the version and the build configuration; `claire-tools <command> --help` shows the options of one command and an example. The help uses the width of the terminal (60 to 100 columns; otherwise `$COLUMNS`, or 80)
* `--config <file>` reads options from a file (same syntax, `#` starts a comment; a config file may also give the command of `claire-tools`, `claire-test` and `claire-benchmark`); the options are applied where `--config` appears, so options given after it override those in the file; `--print-config` prints the settings in this format
* exit codes: 0 success, 1 failure while running, 2 invalid command line or config file, 3 the solver did not converge (`claire` prints "solver not converged", e.g., when the line search fails; stopping at the iteration limit counts as converged only if it was set with `--newton-max-iter`, `--presolve-max-iter` or `--preset`, not at the default limit of 50 iterations)
* errors and warnings go to stderr; colors (and bold text in the help) only on a terminal and not if `NO_COLOR` is set
* not supported (unlike `getopt`): bundled short options (`-vv`; use `-v -v`), values attached to short options (`-oout/`; use `-o out/`), abbreviated long options (`--grid` for `--grid-size`)

The programs are `claire` (registration), `claire-tools` (post-processing; one command per task), `claire-test` (unit tests) and `claire-benchmark` (benchmarks). They were called `claire`, `clairetools`, `test` and `benchmark`.

**The old option names still work**: each prints a warning with its new name (on stderr). They will be removed in a later version. Old options that have no effect are still accepted and print "has no effect" (see [Options without effect](#noeffect)).

**Changes in meaning** <a name="changes"></a> (everything else behaves as before):

* `--preconditioner none` means no preconditioner (the old `-precond nopc`). The old `-precond none` also replaced the Hessian with the identity (steepest descent); that is now `--hessian identity`. The old spelling `-precond none` keeps its old meaning.
* `--config <file>`: options given after it override the file. The old `-config <file>` keeps its old rule (the file overrides the command line, wherever `-config` appears).
* `-o`, `--output <path>`: if the value ends with `/` or is an existing directory, the output files are written into it; otherwise the value is a prefix of the file names, as before (`-o out/run1_` writes `out/run1_velocity-field-x1.nii.gz`). Previously `-x out` wrote `outvelocity-field-x1.nii.gz` even if `out` was a directory.
* `claire-tools` warns about options that the selected command does not use (e.g., `--labels` with `transport-image`); previously they were ignored.
* `--sigma` (smoothing of the input images, in voxels) is a real number (previously it was truncated to an integer).
* `--preset` sets the numbers of iterations and the tolerances; options given on the command line or in a config file take precedence (e.g., `--newton-rtol`, `--newton-max-iter`, `--krylov-max-iter`, `--regularization`). The `-smooth` presets select `h2-norm` only without `--regularization`, the `-aggressive` presets keep the default norm, and `--preset fast` works with every norm. Previously the presets overwrote these options (e.g., `--preset fast` turned `h2-seminorm` into `h2-norm` and failed with `h3-seminorm`), and the `-smooth` presets combined `h2-norm` with the penalty on div(v) of the default.
* `-o`, `--output` (and the folder of `--output-file` of `claire-tools`): the folder must exist; the programs stop before they run (exit code 2) if it does not or is not writable. Previously a missing folder stopped `claire` when it wrote the results, after the solve.
* `--reference` and `--template` can be repeated for several image components; the number of components is the number of files (previously each `-mr`/`-mt` set it to 1, so repeating them failed with a size mismatch). `--components` must match it.

## claire

### Input
| old | new | notes |
|---|---|---|
| `-mr <file>` | `-r, --reference <file>` | repeat for several components; the number of components is the number of files |
| `-mt <file>` | `-t, --template <file>` | |
| `-mrc <n> <files>`, `-mtc <n> <files>` | `--reference`, `--template` once per file | old form still accepted |
| `-mrf <file>` | `--reference-list <file>` | text file, one image per line |
| `-mtf <file>` | `--template-list <file>` | |
| `-mask <file>` | `--mask <file>` | weight of the distance in [0, 1], e.g. a smooth indicator function of the region to match; `sl2` and `ncc` (with `ncc`, the correlation of the inner product weighted by the mask; previously wrong in the GPU build); also with `--scale-continuation` (previously not used there); images from files (not with `--synthetic`) |
| `-objwts <w1,...>` | `--component-weights <w1,...>` | |
| `-nc <int>` | `--components <int>` | synthetic problems (with images, the number of files) |
| `-v1`, `-v2`, `-v3 <file>` | `--velocity-x1`, `--velocity-x2`, `--velocity-x3 <file>` | initial guess |
| `-sigma <int>[x<int>x<int>]` | `--sigma <dbl>[x<dbl>x<dbl>]` | smoothing of the input images (voxels); images from files, not with `--scale-continuation` (it smooths with sigma 32, 16, 8, 4, 2, 1) |
| `-disablesmoothing` | `--no-smoothing` | images from files, not with `--scale-continuation` |
| `-disablerescaling` | `--no-rescaling` | intensities of images from files are rescaled to [0,1] by default |
| `-probmaps` | `--probability-maps` | |

### Output
| old | new | notes |
|---|---|---|
| `-x <path>` | `-o, --output <path>` | folder or prefix (see above) |
| `-format <type>` | `--format <type>` | `nifti`, `netcdf`, `binary`; `hdf5` was accepted but writing failed |
| `-velocity` | `--save velocity` | |
| `-defgrad` | `--save deformation-gradient` | not available in the GPU build (exit code 2) |
| `-detdefgrad` | `--save jacobian` | det(grad(y)) |
| `-defmap` | `--save deformation-map` | |
| `-deffield` | `--save displacement` | also writes its norm |
| `-invdeffield` | `--save inverse-displacement` | |
| `-divdeffield` | `--save displacement-divergence-norm` | div(u)·‖u‖ (`div-displacement-field-norm`); implies `displacement` |
| `-deftemplate` | `--save deformed-template` | |
| `-reference`, `-template` | `--save reference-image`, `--save template-image` | not to be confused with `--reference <file>`, `--template <file>` |
| `-velnorm` | `--save velocity-norm` | |
| `-residual`, `-invresidual` | `--save residual`, `--save inverse-residual` | |
| `-iterates` | `--save iterates` | the iterates (velocity, deformed template) of every iteration |
| `-checkpoints` | `--save checkpoints` | the iterates after every iteration, overwritten each time (restart after a crash) |
| `-timeseries` | `--save time-series` | |
| `-logdistance` | `--log distance` | |
| `-logconvergence` | `--log convergence` | |
| `-loggradient` | `--log gradient` | |
| `-logjacobian` | `--log jacobian` | |
| `-logkrylovres`, `-logrelkrylovres` | `--log krylov-residual`, `--log relative-krylov-residual` | |
| `-logworkload` | `--log workload` | |

The values of `--save` and `--log` can be combined: `--save velocity,deformed-template,jacobian`.

### Regularization and distance
| old | new | values (old values still accepted) |
|---|---|---|
| `-regnorm <type>` | `--regularization <type>` | `h1-seminorm` (`h1s`, `h1sn`), `h2-seminorm` (`h2s`, `h2sn`), `h3-seminorm` (`h3s`, `h3sn`), `h1-norm` (`h1`), `h2-norm` (`h2`), `h3-norm` (`h3`), `h1-seminorm-div` (`h1s-div`; default), `h1-seminorm-stokes` (`h1s-stokes`), `l2-norm` (`l2`); the GPU build rejects `h3-norm` and `h1-seminorm-stokes` (exit code 2) |
| `-beta <dbl>` | `--beta <dbl>` | |
| `-beta-div <dbl>` | `--beta-div <dbl>` | |
| `-distance <type>` | `--distance <type>` | `sl2`, `ncc` (scaled: for the input images, its value is that of `sl2`; computed in double precision, previously in single precision) |
| `-train <type>` | `--beta-search <type>` | `binary`, `binary-beta-div` (`binary2D`: also searches `--beta-div`), `reduce` |
| `-jbound <dbl>` | `--jacobian-bound <dbl>` | lower bound b on det(grad(y)) for `--beta-search` (default 0.1; upper bound 1/b) |
| `-betacont <dbl>` | `--beta-target <dbl>` | continuation in beta down to this value |
| `-betacont2D <dbl> <dbl>` | `--beta-target <dbl> --beta-div-target <dbl>` | continuation in both; old form still accepted |
| `-betainit <dbl>` | `--beta-init <dbl>` | |
| `-beta-div-init`, `-beta-div-min <dbl>` | `--beta-div-init`, `--beta-div-min <dbl>` | |
| `-scalecont` | `--scale-continuation` | with `ncc`, the scale of the distance from the smoothed images of each level (previously of the first level only: the gradient of the later levels was so small that the solver stopped without iterating) |
| `-gridcont` | `--grid-continuation` | not available in the GPU build (exit code 2) |

### Optimization
| old | new | values |
|---|---|---|
| `-optmeth <type>` | `--hessian <type>` | `gauss-newton` (`gn`; default), `full` (`fn`, `full-newton`; not available in the GPU build, exit code 2), `identity` (steepest descent; no preconditioner; was `-precond none`) |
| `-opttol <dbl>` | `--newton-rtol <dbl>` | |
| `-gabs <dbl>` | `--newton-atol <dbl>` | |
| `-maxit <int>[x<int>...]` | `--newton-max-iter <int>[x<int>...]` | one value per level with `--grid-continuation` (not in the GPU build) |
| `-stopcond <int>` | `--stopping-criterion <type>` | `gradient` (`0`; default), `gradient-update-objective` (`1`) |
| `-globalization <type>` | `--globalization <type>` | `none`, `armijo`, `morethuente`, `gpcg`; `ipm` is rejected (exit code 2; PETSc has no such line search); `owarmijo` was removed (12/2026) |
| `-grad <type>` | `--gradient-type <type>` | `l2` (`default`); `sobolev` is rejected until it is fixed (exit code 2) |
| `-preset <type>` | `--preset <type>` | `fast-aggressive`, `fast-smooth`, `accurate-aggressive`, `accurate-smooth` |
| `-fastsolve` | `--preset fast` | fixed numbers of iterations and loose tolerances (inaccurate) |
| `-presolvetol <dbl>` | `--presolve-rtol <dbl>` | |
| `-presolvemaxit <int>` | `--presolve-max-iter <int>` | |
| `-prekrylovmaxit <int>` | `--presolve-krylov-max-iter <int>` | |
| `-nonzeroinitialguess` | `--initial-gradient-step` | start from one steepest-descent step instead of zero |
| `-derivativecheck` | `--check-derivatives` | |
| `-checksymmetry` | `--check-hessian-symmetry` | |

### Krylov method and preconditioner
| old | new | values |
|---|---|---|
| `-krylovmethod <type>` | `--krylov-method <type>` | `pcg`, `fpcg`, `gmres`, `fgmres` |
| `-krylovmaxit <int>` | `--krylov-max-iter <int>` | |
| `-krylovtol <dbl>` | `--krylov-rtol <dbl>` | |
| `-krylovfseq <type>` | `--krylov-forcing <type>` | `none`, `quadratic`, `superlinear` (`suplinear`) |
| `-precond <type>` | `--preconditioner <type>` | `none` (`nopc`), `invreg`, `h0invreg`, `two-level` (`2level`; experimental, not in the GPU build), `h0`, `h0mg`, `symmg`, `syminv`, `symh0mg`; `-precond none` keeps its old meaning (`--hessian identity`) |
| `-pcsolver <type>` | `--pc-solver <type>` | solver of `two-level`: `pcg`, `fpcg`, `gmres`, `fgmres`, `chebyshev` (`cheb`) |
| `-pcsolvermaxit <int>` | `--pc-max-iter <int>` | iteration limit of the preconditioner solve (`h0`, `h0mg`, `symmg`, `two-level`) |
| `-pctolscale <dbl>` | `--pc-rtol-factor <dbl>` | tolerance of the `two-level` solve = factor × Krylov tolerance (with `--krylov-method pcg` or `gmres`) |
| `-pctolint <dbl>` | `--pc-two-level-rtol-factor <dbl>` | tolerance of the H0 solve = factor × Krylov tolerance (`h0`, `h0mg`, `symmg`; despite the name, not `two-level`) |
| `-pctolintpost <dbl>` | `--pc-two-level-rtol-post <dbl>` | relative tolerance of the fine-grid solve after the coarse-grid correction (`h0mg`) |
| `-pcbeta <dbl>` | `--pc-beta-min <dbl>` | `h0` and `h0mg` use max(beta, this value) |
| `-pch0init <type>` | `--pc-h0-init <type>` | `m0`, `m1` (`h0`, `h0mg`) |
| `-reesteigvals <type>` | `--pc-reestimate-eigenvalues <type>` | `krylov`, `newton` (`two-level` with `chebyshev`) |
| `-monitorpcsolver` | `--monitor-pc-solver` | (`two-level`) |

Each of the `--pc-*` options is read only by the preconditioners in parentheses; with another preconditioner, `claire` prints the warning "has no effect", and `--print-config` writes these options only if they were given. The same warning for `--sigma`, `--no-smoothing` and `--no-rescaling` with `--synthetic`, for `--sigma` and `--no-smoothing` with `--scale-continuation`, and for `--fast-leray` without `--pde-differentiation finite` and `h1-seminorm-div`.

### Transport equations and jacobian
| old | new | values |
|---|---|---|
| `-pdesolver <type>` | `--pde-solver <type>` | `semi-lagrangian` (`sl`), `rk2` (not available in the GPU build: exit code 2) |
| `-nt <int>` | `--time-steps <int>` | |
| `-iporder <int>` | `--interp-order <int>` | `1`, `3` |
| `-rkorder <int>` | `--rk-order <int>` | `2`, `4` (`4` is not available in the GPU build: exit code 2) |
| `-diffpde <type>` | `--pde-differentiation <type>` | differentiation of the first-order operators of the transport equations: `spectral` (default); `finite`: finite differences for the gradients of the images and for div(v); `finite-gradient`: finite differences for the gradients of the images, div(v) spectral. The regularization operators, their inverses and det(grad(y)) are always spectral |
| `-adapttimestep` | `--adapt-time-steps` | |
| `-cflnumber <dbl>` | `--cfl <dbl>` | |
| `-monitorcflnumber` | `--monitor-cfl` | |
| `-fastpde` | `--fast-pde` | |
| `-fastleray` | `--fast-leray` | Leray projection with finite differences: with `--pde-differentiation finite` and `h1-seminorm-div` (no effect otherwise) |
| `-savestategrad` | `--precompute-state-gradient` | keeps the gradient of the state in memory |
| `-savestategradx` | `--precompute-interpolated-state-gradient` | |
| `-monitordefgrad` | `--monitor-jacobian` | |
| `-invdefgrad` | `--jacobian-of-inverse` | `--save jacobian` writes det(grad(y)) of the inverse map (mean 1) |
| `-detdefgradfromdeffield` | `--jacobian-from-displacement` | not available in the GPU build (exit code 2) |

### Parallelism, synthetic problems, other
| old | new | notes |
|---|---|---|
| `-nthreads <int>` | `--threads <int>` | |
| `-np <int>x<int>` | `--mpi-grid <int>x<int>` | no effect in the GPU build (a warning): the ranks split the grid along x1 |
| `-nx <int>x<int>x<int>` | `--grid-size <int>x<int>x<int>` | |
| `-synthetic <int>` | `--synthetic <int>` | `0` to `5` (larger values used to run problem 0) |
| `-nozeroinit` | `--synthetic-exact-init` | start from the velocity of the synthetic problem instead of zero |
| `-verbosity <int>` | `--verbosity <int>`, or `-v, --verbose` (repeat) | |
| `-debug`, `-develop` | `--debug`, `--develop` | verbosity 3, 4 |
| `-config <file>` | `--config <file>` | old `-config`: the file overrides the command line (see [Changes in meaning](#changes)) |
| `-help`, `-advanced` | `--help`, `--help-all` | |
| (new) | `--print-config`, `--version` | |

### Options without effect <a name="noeffect"></a>
Accepted (with the warning "has no effect"), but without a new name: `--regularization-differentiation <type>` (old `-diffreg <type>`; removed in 11/2026: the regularization operators and their inverses are always spectral; finite differences for the first-order operators: `--pde-differentiation finite`), `-lowmem`, `-i <path>` (claire and claire-tools), `-ffttol <dbl>`, `-hessshift <dbl>`, `-gridscale <dbl>` (claire), `-pctolintpre <dbl>`, `-saveprob` and `-velocity` (claire-tools).

## claire-tools (was clairetools)

`claire-tools <command> [options]`; the old action flags still select the command.

| old flag | new command | |
|---|---|---|
| `-defgrad`, `-detdefgrad`, `-deffield`, `-invdeffield`, `-divdeffield`, `-defmap` | `deformation-fields --save <list>` | list values: `deformation-gradient`, `jacobian`, `displacement`, `inverse-displacement`, `displacement-divergence-norm`, `deformation-map`, `time-series` (old `-timeseries`) |
| `-invdetdefgrad` | `deformation-fields --save jacobian --jacobian-of-inverse` | as in `claire` |
| `-deformimage` | `transport-image` | |
| `-tlabelmap` | `transport-label-map` | |
| `-tprobmap` | `transport-probability-maps` | |
| `-computeravensmap` | `ravens-map` | |
| `-residual` | `residual` | |
| `-error` | `error` | |
| `-resample` | `resample` | |
| `-smooth <int>[x<int>x<int>]` | `smooth --sigma <dbl>[x<dbl>x<dbl>]` | |
| `-convert 2nii\|2nc` | `convert --format nifti\|netcdf` | |
| `-csynvel` | `synthetic-velocity` | |
| `-analyze` | `analyze` | |

| old | new | used by |
|---|---|---|
| `-ifile <file>` | `--input <file>` | most commands |
| `-ifilevec <n> <files>` | `--input` once per file | old form still accepted |
| `-dice` and `-iref <file>` | `--dice <file>` | `transport-label-map`: Dice score against this reference label map |
| `-xfile <file>` | `--output-file <file>` | |
| `-x <path>` | `-o, --output <path>` | folder or prefix, as in `claire` |
| `-mr`, `-mt <file>` | `-r, --reference`, `-t, --template <file>` | `residual`, `error` |
| `-v1`, `-v2`, `-v3 <file>` | `--velocity-x1`, `--velocity-x2`, `--velocity-x3 <file>` | |
| `-labels <l1,...>` | `--labels <l1,...>` | |
| `-bckglabel <int>` | `--background-label <int>` | |
| `-r2t` | `--reference-to-template` | |
| `-scale <dbl>` | `--grid-scale <dbl>` | `resample` |
| `-nxnew <int>x<int>x<int>` | `--new-grid-size <int>x<int>x<int>` | `resample` |
| `-shift <dbl>`, `-valuescale <dbl>` | `--value-shift <dbl>`, `--value-scale <dbl>` | |
| `-norm` | `--rescaling` | rescale the intensities to [0,1] (`claire` does this by default) |
| `-fit`, `-clip` | `--fit-to-input`, `--clip-negative` | |
| `-usenc` | `--format netcdf` | |
| `-pdesolver <type>` | `--pde-solver <type>` | as in `claire`, and `rk2a` (deformation fields only) |
| shared options | as in `claire` | `--grid-size`, `--time-steps`, `--interp-order`, `--adapt-time-steps`, `--cfl`, `--monitor-cfl`, `--sigma`, `--no-smoothing`, `--jacobian-from-displacement`, `--jacobian-of-inverse`, `--threads`, `--mpi-grid`, `--verbosity`, `--debug` |

## claire-test (was test)

`claire-test <test> [options]`, e.g. `claire-test regularization --grid-size 64`.

| old | new |
|---|---|
| `-interp`, `-forward`, `-trajectory`, `-gradient`, `-hessian` | `interpolation`, `forward`, `trajectory`, `gradient`, `hessian` |
| `-reg`, `-diff`, `-spec` | `regularization`, `differentiation`, `spectral` (the old short names also work: `reg`, `diff`, `spec`, `interp`) |
| `-jacobian`, `-registration` | `jacobian`, `registration` |
| `-rep <int>` | `--repeats <int>` |
| `-optmeth gn\|fn` | `--hessian gauss-newton\|full` |
| other options | as in `claire` |

## claire-benchmark (was benchmark)

`claire-benchmark <benchmark> [options]`.

| old | new |
|---|---|
| `-forward`, `-gradient` | `forward`, `gradient` |
| `-hessmatvec` | `hessian-matvec` |
| `-terror` | `transport-error` |
| (new) | `fft` |
| `-repeats <int>` | `--repeats <int>` |
| `-logwork` | `--log workload` |
| other options | as in `claire` |
