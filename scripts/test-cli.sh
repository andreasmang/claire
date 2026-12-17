#!/usr/bin/env bash
# End-to-end tests of the command lines of claire, claire-tools, claire-test and
# claire-benchmark: runs them on a small synthetic problem and checks the exit codes, the
# error messages and the output files; old and new option names must give identical files.
# Needs a GPU (the CUDA build). Run by 'make test' and 'make test-cli'.
#
# Usage: test-cli.sh <bin dir> [launch command]
#   e.g. test-cli.sh bin "srun --overlap -n 1 --mpi=pmix"
# Every program is started with the launch command (one MPI program per launch). Outputs and
# logs go to <bin dir>/test-cli; only failed checks are printed, then a summary.
set -u

bin=${1:?usage: test-cli.sh <bin dir> [launch command]}
launch=${2:-}
work=$bin/test-cli
logs=$work/logs
rm -rf "$work"
mkdir -p "$logs"

checks=0
failures=0
# check <status> <description>: status 0 is a pass
check() {
  checks=$((checks + 1))
  if [[ $1 != 0 ]]; then
    failures=$((failures + 1))
    printf '  [FAIL] %s\n' "$2"
  fi
}

# run <name> <expected exit code> <program> <args...>: stdout and stderr go to
# logs/<name>.out and logs/<name>.err
run() {
  local name=$1 expected=$2 prog=$3
  shift 3
  if [[ ! -x $bin/$prog ]]; then
    check 1 "$name: $bin/$prog not found"
    return
  fi
  local rc=0
  # $launch is split into words on purpose (e.g., srun --overlap -n 1)
  # shellcheck disable=SC2086
  $launch "$bin/$prog" "$@" > "$logs/$name.out" 2> "$logs/$name.err" || rc=$?
  [[ $rc == "$expected" ]]
  check $? "$name: exit code $rc, expected $expected (see $logs/$name.err)"
}

# contains <name> <out|err> <text>: the output of run <name> contains the text
contains() {
  grep -qF -- "$3" "$logs/$1.$2"
  check $? "$1: $2 does not contain '$3'"
}

# same <file> <file>: the files are identical
same() {
  cmp -s "$1" "$2"
  check $? "${1#"$work"/} and ${2#"$work"/} differ"
}

# written <file>: the file exists and is not empty
written() {
  [[ -s $1 ]]
  check $? "${1#"$work"/} not written"
}

# near <value> <expected> <tolerance> <description>: |value - expected| <= tolerance
near() {
  awk -v a="$1" -v b="$2" -v t="$3" 'BEGIN {d = a - b; if (d < 0) d = -d; exit !(d <= t)}'
  check $? "$4 is $1, expected $2 (+- $3)"
}

# between <value> <min> <max> <description>: min <= value <= max (fails for an empty value)
between() {
  awk -v a="$1" -v lo="$2" -v hi="$3" 'BEGIN {exit !(a != "" && a + 0 >= lo && a + 0 <= hi)}'
  check $? "$4 is ${1:-missing}, expected between $2 and $3"
}

mkdir -p "$work/new" "$work/old" "$work/repeat" "$work/cfg" "$work/tools" "$work/tools-old"

# ---------------------------------------------------------------------- claire
run claire-help 0 claire --help
contains claire-help out "Usage: claire -r <reference> -t <template> [options]"
contains claire-help out "Examples:"
# not a terminal: no escape codes, and lines of at most $COLUMNS characters (80 if not set; 60 to 100)
! grep -q $'\x1b' "$logs/claire-help.out"
check $? "claire-help: escape codes in the help, which is not written to a terminal"
width=$(awk -v c="${COLUMNS:-80}" 'BEGIN { print (c < 60 ? 60 : c > 100 ? 100 : c) }')
[[ $(awk '{ if (length > n) n = length } END { print n + 0 }' "$logs/claire-help.out") -le $width ]]
check $? "claire-help: lines wider than $width characters"
run claire-noargs 0 claire
contains claire-noargs out "Usage: claire -r <reference> -t <template> [options]"
run claire-version 0 claire --version
contains claire-version out "claire (CLAIRE)"
# from another folder (with BUILD_PYTHON=yes, the programs must find lib/libclaire.so by their
# run path, not relative to the current folder)
binabs=$(cd "$bin" && pwd)
rc=0
# shellcheck disable=SC2086
(cd "$logs" && $launch "$binabs/claire" --version > claire-elsewhere.out 2> claire-elsewhere.err) || rc=$?
check $rc "claire-elsewhere: claire --version in another folder: exit code $rc (see $logs/claire-elsewhere.err)"
run claire-typo 2 claire --regularizaton h2s
contains claire-typo err "did you mean --regularization?"
run claire-number 2 claire --synthetic 0 --beta abc
contains claire-number err "expects a number"
run claire-nooutput 2 claire --synthetic 0 --save velocity
contains claire-nooutput err "--save needs an output folder (--output)"
run claire-conflict 2 claire --synthetic 0 --beta-search binary --beta-target 1e-3
contains claire-conflict err "cannot be combined"
# the output folder must exist (also the folder of a prefix); checked before the solve, and not
# created (12/2026; previously a PETSc error when claire wrote the results, after the solve)
run claire-nofolder 2 claire --synthetic 0 -o "$work/nofolder/" --save velocity
contains claire-nofolder err "the output folder '$work/nofolder/' does not exist"
run claire-nofolder-prefix 2 claire --synthetic 0 -o "$work/nofolder/run1_" --save velocity
contains claire-nofolder-prefix err "the output folder '$work/nofolder/' does not exist"
[[ ! -e $work/nofolder ]]
check $? "claire-nofolder: claire created the output folder"
# a grid too small for the interpolation on each task: every task stops, exit code 2 (12/2026;
# previously a PETSc error with exit code 60 on the tasks with too few grid planes)
run claire-smallgrid 2 claire --synthetic 0 --grid-size 2x2x16
contains claire-smallgrid err "is too small for"
# an input file that is not an image: exit code 2 (previously a PETSc error, exit code 1)
echo "not an image" > "$work/notanimage.nii"
run claire-notanimage 2 claire -r "$work/notanimage.nii" -t "$work/notanimage.nii"
contains claire-notanimage err "could not read the image"

# --preset sets the iterations and the tolerances; options given explicitly take precedence
# (12/2026; previously the presets overwrote --regularization, --newton-rtol and the iteration
# limits, and --preset fast failed with h3-seminorm, but ran on with exit code 0)
# setting <name> <label>: the value after <label> in the settings that run <name> displays
setting() {
  sed 's/\x1b\[[0-9;]*m//g' "$logs/$1.out" |
    awk -v l="$2" 'index($0, l) {s = substr($0, index($0, l) + length(l)); gsub(/^ +| +$/, "", s); print s; exit}'
}
run claire-preset-fast 0 claire --synthetic 0 --grid-size 16 --preset fast
[[ $(setting claire-preset-fast "max newton iterations") == 20 && $(setting claire-preset-fast "max krylov iterations") == 5 ]]
check $? "claire-preset-fast: iteration limits $(setting claire-preset-fast "max newton iterations"), $(setting claire-preset-fast "max krylov iterations"), expected 20, 5"
run claire-preset-explicit 0 claire --synthetic 0 --grid-size 16 --preset fast --regularization h3-seminorm \
    --newton-rtol 1e-3 --newton-max-iter 2 --krylov-max-iter 7
[[ $(setting claire-preset-explicit "regularization model v") == "h3-seminorm (beta="* ]]
check $? "claire-preset-explicit: regularization $(setting claire-preset-explicit "regularization model v"), expected h3-seminorm"
near "$(setting claire-preset-explicit "||g(v)||/||g(v0)|| <= tol")" 1e-3 1e-9 "claire-preset-explicit: --newton-rtol"
[[ $(setting claire-preset-explicit "max newton iterations") == 2 && $(setting claire-preset-explicit "max krylov iterations") == 7 ]]
check $? "claire-preset-explicit: iteration limits $(setting claire-preset-explicit "max newton iterations"), $(setting claire-preset-explicit "max krylov iterations"), expected 2, 7"
# without --regularization, the smooth presets select h2-norm (without the penalty on div(v))
run claire-preset-smooth 0 claire --synthetic 0 --grid-size 16 --preset fast-smooth
[[ $(setting claire-preset-smooth "regularization model v") == "h2-norm (beta="* ]] && ! grep -q "regularization model w" "$logs/claire-preset-smooth.out"
check $? "claire-preset-smooth: regularization $(setting claire-preset-smooth "regularization model v"), expected h2-norm without a penalty on div(v)"
# (2 Newton iterations: in single precision, h2-seminorm with the default beta stalls before the
# tolerance 1e-2, at a relative gradient of 2.2e-2 on 16^3)
run claire-preset-smooth-h2s 0 claire --synthetic 0 --grid-size 16 --preset accurate-smooth --regularization h2-seminorm \
    --newton-max-iter 2
[[ $(setting claire-preset-smooth-h2s "regularization model v") == "h2-seminorm (beta="* ]]
check $? "claire-preset-smooth-h2s: regularization $(setting claire-preset-smooth-h2s "regularization model v"), expected h2-seminorm"
near "$(setting claire-preset-smooth-h2s "||g(v)||/||g(v0)|| <= tol")" 1e-2 1e-9 "claire-preset-smooth-h2s: tolerance of the preset"

# a registration with the new names, and the same one with the old names; -o with an
# existing folder writes into it
new=(--synthetic 0 --grid-size 32 --newton-rtol 1e-2 --save velocity,jacobian,template-image)
old=(-synthetic 0 -nx 32 -opttol 1e-2 -velocity -detdefgrad -template)
run claire-new 0 claire "${new[@]}" -o "$work/new"
for f in velocity-field-x1 velocity-field-x2 velocity-field-x3 det-deformation-grad template-image; do
  written "$work/new/$f.nii.gz"
done
# the metrics of the solve only with --verbosity 2 (previously an empty file)
[[ ! -e $work/new/registration_results_metrics.csv ]]
check $? "claire-new: registration_results_metrics.csv written without --verbosity 2"
run claire-old 0 claire "${old[@]}" -x "$work/old/"
contains claire-old err "warning: -nx is an old name; use --grid-size"
contains claire-old err "warning: -velocity is an old name; use --save velocity"

# old and new names give the same settings
run claire-new-settings 0 claire "${new[@]}" -o "$work/new" --print-config
run claire-old-settings 0 claire "${old[@]}" -x "$work/new/" -printconfig
same "$logs/claire-new-settings.out" "$logs/claire-old-settings.out"

# and the same files, if the registration is reproducible: two runs of the same registration
# can differ in the last digits, and then the output files are not compared
run claire-repeat 0 claire "${new[@]}" -o "$work/repeat"
written "$work/repeat/velocity-field-x1.nii.gz"
reproducible=yes
cmp -s "$work/new/velocity-field-x1.nii.gz" "$work/repeat/velocity-field-x1.nii.gz" || reproducible=no
if [[ $reproducible == yes ]]; then
  for f in velocity-field-x1 velocity-field-x2 velocity-field-x3 det-deformation-grad template-image; do
    same "$work/new/$f.nii.gz" "$work/old/$f.nii.gz"
  done
else
  echo "  note: two runs of the same registration differ; their output files are not compared"
fi

# --print-config writes the settings; --config repeats the run
run claire-print 0 claire --synthetic 0 --grid-size 32 --newton-rtol 1e-2 -o "$work/cfg" --save velocity \
    --print-config
contains claire-print out "--save velocity"
# not written unless given: a config file would set the iteration limit (see below)
! grep -q -- "--newton-max-iter" "$logs/claire-print.out"
check $? "claire-print: --newton-max-iter written although it was not given"
cp "$logs/claire-print.out" "$work/run.cfg"
run claire-config 0 claire --config "$work/run.cfg"
# the options of the preconditioners are written only if given (they would give warnings)
! grep -q "has no effect" "$logs/claire-config.err"
check $? "claire-config: a warning for an option written by --print-config"
written "$work/cfg/velocity-field-x1.nii.gz"
[[ $reproducible == yes ]] && same "$work/new/velocity-field-x1.nii.gz" "$work/cfg/velocity-field-x1.nii.gz"

# --config: options after it override the file; the old -config: the file overrides them
printf -- '--beta 0.1   # from the file\n' > "$work/beta.cfg"
run claire-newconfig 0 claire --synthetic 0 --config "$work/beta.cfg" --beta 0.02 --print-config
contains claire-newconfig out "--beta 0.02"
run claire-oldconfig 0 claire --synthetic 0 -config "$work/beta.cfg" --beta 0.02 --print-config
contains claire-oldconfig out "--beta 0.1"
contains claire-oldconfig err "warning: -config is an old name"

# --verbosity 2 writes the metrics of the solve, also with a prefix as the value of -o
# (previously into a folder named like the prefix, i.e., not at all, and without -o, at the
# root of the file system)
mkdir -p "$work/metrics"
run claire-metrics 0 claire --synthetic 0 --grid-size 32 --newton-rtol 1e-2 --verbosity 2 -o "$work/metrics/run1_"
written "$work/metrics/run1_registration_results_metrics.csv"
between "$(awk -F, '$1 == "relative mismatch" {print $2}' "$work/metrics/run1_registration_results_metrics.csv" 2> /dev/null)" \
  0 0.2 "claire-metrics: relative mismatch in run1_registration_results_metrics.csv"

# usage errors and warnings (previously --synthetic 6 ran problem 0, --hessian full and
# --globalization ipm stopped with an internal error, and the GPU build ignored --mpi-grid silently)
run claire-synthetic-range 2 claire --synthetic 6
contains claire-synthetic-range err "--synthetic must be 0, 1, ..., 5"
run claire-hessian-full 2 claire --synthetic 0 --hessian full
contains claire-hessian-full err "--hessian full is not available in the GPU build"
run claire-ipm 2 claire --synthetic 0 --globalization ipm
contains claire-ipm err "--globalization ipm is not available"
run claire-mpi-grid 0 claire --synthetic 0 --grid-size 32 --newton-max-iter 1 --mpi-grid 1x1
contains claire-mpi-grid err "warning: --mpi-grid has no effect in the GPU build"
# options of the preconditioners that the selected one does not read (previously ignored silently)
run claire-pc-unused 0 claire --synthetic 0 --grid-size 32 --newton-max-iter 1 --pc-beta-min 0.1 --pc-solver gmres
contains claire-pc-unused err "warning: --pc-beta-min has no effect with --preconditioner invreg (read by h0, h0mg)"
contains claire-pc-unused err "warning: --pc-solver has no effect in the GPU build"
run claire-pc-used 0 claire --synthetic 0 --grid-size 32 --newton-max-iter 1 --preconditioner h0mg \
    --pc-two-level-rtol-post 0.1 --pc-beta-min 0.1
! grep -q "has no effect" "$logs/claire-pc-used.err"
check $? "claire-pc-used: a warning for an option that h0mg reads"
# options without effect with the other options (previously ignored silently)
run claire-synthetic-smoothing 0 claire --synthetic 0 --grid-size 32 --newton-max-iter 1 --sigma 2 --no-smoothing \
    --no-rescaling
contains claire-synthetic-smoothing err "warning: --sigma has no effect with --synthetic"
contains claire-synthetic-smoothing err "warning: --no-smoothing has no effect with --synthetic"
contains claire-synthetic-smoothing err "warning: --no-rescaling has no effect with --synthetic"
run claire-fast-leray 0 claire --synthetic 0 --grid-size 32 --newton-max-iter 1 --fast-leray
contains claire-fast-leray err "warning: --fast-leray has no effect"
run claire-fast-leray-finite 0 claire --synthetic 0 --grid-size 32 --newton-max-iter 1 --fast-leray \
    --pde-differentiation finite
! grep -q "has no effect" "$logs/claire-fast-leray-finite.err"
check $? "claire-fast-leray-finite: a warning for --fast-leray with finite differences"
# --globalization owarmijo was removed (12/2026; a line search for L1 problems)
run claire-owarmijo 2 claire --synthetic 0 --globalization owarmijo
contains claire-owarmijo err "invalid value for --globalization: owarmijo"
# --gradient-type sobolev does not register the images (12/2026): rejected until it is fixed
run claire-sobolev 2 claire --synthetic 0 --gradient-type sobolev
contains claire-sobolev err "--gradient-type sobolev is not available"

# the iteration limit counts as converged only if it was set (--newton-max-iter, --preset;
# previously also the default limit, 50): steepest descent stops at the limit
run claire-maxiter-default 3 claire --synthetic 0 --grid-size 32 --hessian identity
contains claire-maxiter-default out "solver not converged"
run claire-maxiter-set 0 claire --synthetic 0 --grid-size 32 --hessian identity --newton-max-iter 5
contains claire-maxiter-set out "solver converged"
# not available in the GPU build (previously --rk-order 4 computed no trajectory, and the others
# stopped with a CUDA error or a segmentation fault)
run claire-rk4 2 claire --synthetic 0 --rk-order 4
contains claire-rk4 err "--rk-order 4 is not available in the GPU build"
run claire-rk2 2 claire --synthetic 0 --pde-solver rk2
contains claire-rk2 err "--pde-solver rk2 is not available in the GPU build"
run claire-defgrad 2 claire --synthetic 0 -o "$work/new" --save deformation-gradient
contains claire-defgrad err "--save deformation-gradient is not available in the GPU build"
run claire-jacobian-disp 2 claire --synthetic 0 --jacobian-from-displacement
contains claire-jacobian-disp err "--jacobian-from-displacement is not available in the GPU build"

# --save velocity-norm (previously not implemented on the GPU: the file held whatever was in
# memory): max |v_i| <= max ||v|| <= sqrt(3) max |v_i|
mkdir -p "$work/velnorm"
run claire-velnorm 0 claire --synthetic 0 --grid-size 32 --newton-rtol 1e-2 -o "$work/velnorm" \
    --save velocity,velocity-norm
vmax=0
for c in 1 2 3; do
  run claire-velnorm-x$c 0 claire-tools analyze --input "$work/velnorm/velocity-field-x$c.nii.gz"
  vmax=$(awk -v m="$vmax" '$2 == "value" && ($1 == "min" || $1 == "max") {a = $3 < 0 ? -$3 : $3; if (a > m) m = a}
                            END {print m}' "$logs/claire-velnorm-x$c.out")
done
run claire-velnorm-norm 0 claire-tools analyze --input "$work/velnorm/velocity-field-norm.nii.gz"
nmin=$(awk '$1 == "min" && $2 == "value" {print $3; exit}' "$logs/claire-velnorm-norm.out")
nmax=$(awk '$1 == "max" && $2 == "value" {print $3; exit}' "$logs/claire-velnorm-norm.out")
between "$nmin" 0 "$vmax" "claire-velnorm: minimum of the norm of the velocity"
between "$nmax" "$(awk -v v="$vmax" 'BEGIN {print 0.999 * v}')" "$(awk -v v="$vmax" 'BEGIN {print 1.7321 * v}')" \
  "claire-velnorm: maximum of the norm of the velocity (max |v_i| = $vmax)"

# ---------------------------------------------------------------------- solver
# registrations of the synthetic problem with the models, preconditioners and continuation
# methods of the solver (about 1 s each): each must converge (exit code 0; 3 if it does not)
# and reduce the relative mismatch below a bound (measured values in the comments; 1 and 2
# ranks, 32^3)

# mismatch <name>: the relative mismatch in the last row of the iteration table of run <name>
mismatch() {
  awk '/^  [0-9][0-9][0-9] [0-9][0-9][0-9][0-9] [0-9][0-9][0-9][0-9] / {m = $5} END {print m}' "$logs/$1.out"
}
# jacobian <name> <min|max>: the last min or max of det(grad(y)) that run <name> printed
jacobian() {
  sed -n 's/.*det(grad(y)) : (min, mean, max) = (\([^,]*\), [^,]*, \([^)]*\)).*/\1 \2/p' "$logs/$1.out" |
    tail -1 | awk -v w="$2" '{print (w == "min" ? $1 : $2)}'
}
# iterations <name>: the Gauss-Newton iterations of run <name>, summed over the levels of a
# continuation
iterations() {
  awk '/^  [0-9][0-9][0-9] [0-9][0-9][0-9][0-9] [0-9][0-9][0-9][0-9] / {
         i = $1 + 0; if (i < p) n += p; p = i
       }
       END { print n + p }' "$logs/$1.out"
}
# solve <name> <largest relative mismatch> <options...>
solve() {
  local name=$1 tol=$2
  shift 2
  run "$name" 0 claire --synthetic 0 --grid-size 32 "$@"
  contains "$name" out "solver converged"
  between "$(mismatch "$name")" 0 "$tol" "$name: relative mismatch"
}

solve solver-h1-seminorm 0.2 --regularization h1-seminorm      # 0.073
solve solver-h1-norm     0.2 --regularization h1-norm          # 0.073
solve solver-h2-seminorm 0.6 --regularization h2-seminorm      # 0.45 (smoother)
solve solver-h2-norm     0.6 --regularization h2-norm          # 0.45
solve solver-ncc         0.2 --distance ncc                    # 0.081
solve solver-h0          0.2 --preconditioner h0               # 0.075
solve solver-h0mg        0.2 --preconditioner h0mg             # 0.075
solve solver-symmg       0.2 --preconditioner symmg            # 0.076
solve solver-scale-cont  0.2 --scale-continuation              # 0.094
solve solver-pde-finite  0.2 --pde-differentiation finite     # 0.074
solve solver-pde-finite-gradient 0.2 --pde-differentiation finite-gradient  # 0.074
solve solver-beta-target 0.02 --beta-target 1e-3               # 0.0018
solve solver-gradient-update-objective 0.2 --stopping-criterion gradient-update-objective  # 0.074, 0.075 (2 iterations)

# --beta-search: the smallest beta for which det(grad(y)) stays in [b, 1/b] (default b = 0.1;
# previously 0.25).
# On this problem det(grad(y)) stays near 1 (0.82 to 1.28), so the bound is not reached, and
# both searches return the smallest beta allowed, 1e-4 (previously binary: 1.1e-5; its bisection
# went on below the smallest beta).
for search in binary reduce; do
  solve "solver-beta-search-$search" 0.1 --beta-search $search
  contains "solver-beta-search-$search" out "estimated regularization parameter betav="
  between "$(jacobian "solver-beta-search-$search" min)" 0.1 1 "solver-beta-search-$search: min det(grad(y))"    # 0.82
  between "$(jacobian "solver-beta-search-$search" max)" 1 10 "solver-beta-search-$search: max det(grad(y))"    # 1.28
done

# betav <name>: the regularization parameter that the --beta-search run <name> estimated
betav() {
  sed -n 's/.*estimated regularization parameter betav=\([^ ]*\).*/\1/p' "$logs/$1.out" | tail -1
}
# betadiv <name>: the beta-div that the --beta-search binary-beta-div run <name> estimated
betadiv() {
  sed -n 's/.*estimated regularization parameter beta-div=\([^ ]*\).*/\1/p' "$logs/$1.out" | tail -1
}
# keptgrad <name>: for the --beta-search run <name>, the relative difference between ||g|| in the
# block "convergence criteria" and ||g|| in the last iteration of the solve of the returned
# solution (that of the estimated beta; for binary-beta-div, that of the estimated beta-div if
# the search for beta-div kept one); empty if one of them is missing. The block must describe
# that solve, not the last trial (before the fix, e.g., the trial that reached the bound: 8.4e-3)
keptgrad() {
  awk -v b="$(betav "$1")" -v w="$(betadiv "$1")" '
    / level [0-9]+ \(/ { k = 0 }
    / level [0-9]+ \( ?betav?=/ {
      s = $0; sub(/.*\( ?betav?=/, "", s); sub(/[;) ].*/, "", s); k = (s + 0 == b + 0); next
    }
    / level [0-9]+ \(beta\*=[^;]*; betaw=/ {
      s = $0; sub(/.*betaw=/, "", s); sub(/;.*/, "", s); k = (w != "" && s + 0 == w + 0); next
    }
    /^  [0-9][0-9][0-9] [0-9][0-9][0-9][0-9] [0-9][0-9][0-9][0-9] / { if (k) g = $7 }
    /^ convergence criteria/ { c = 1; next }
    c && /\|\|g\|\| = / && r == "" { r = $5 }
    END { if (g != "" && r != "" && g + 0 != 0) { d = (r - g)/g; if (d < 0) d = -d; printf "%g\n", d } }
  ' "$logs/$1.out"
}
for name in solver-beta-search-binary solver-beta-search-reduce; do
  between "$(betav $name)" 9.9e-5 1.01e-4 "$name: estimated beta (the smallest beta, 1e-4)"
  between "$(keptgrad $name)" 0 1e-5 "$name: ||g|| of the convergence criteria vs the returned solution"
done
# lsgap <name>: over the line searches of run <name> (with -tao_ls_monitor), the largest relative
# difference between the objective at a step below 1e-5 and at the iterate (step 0); 0 if no line
# search reaches such a step. Before the fix, each trial step moved the iterate (x + s, x + 1.5s,
# x + 1.75s, ...), so the objective went to its value at x + 2s instead (for this run: 5.6e-3).
lsgap() {
  awk '$2 == "LS" && $3 == "Function" {
         f = $5 + 0; s = $8 + 0
         if ($1 == 0) { f0 = f; next }
         if (s < 1e-5 && f0 != 0) { d = (f - f0)/f0; if (d < 0) d = -d; if (d > m) m = d }
       }
       END { printf "%g\n", m + 0 }' "$logs/$1.out"
}
# A bound that is reached: b = 0.995 is reached already for the initial beta 1 (min 0.985), so
# both searches increase beta (binary: 3.25, reduce: 10). The printed det(grad(y)) and the exit
# code are those of the returned solution, not of the last trial (previously: outside the bound,
# and exit code 3 after a last trial that did not converge). The mismatch is close to 1. The
# binary search warm-starts the solver from nearby solutions, so its line searches backtrack.
for search in binary reduce; do
  name="solver-beta-search-$search-bound"
  PETSC_OPTIONS="${PETSC_OPTIONS:+$PETSC_OPTIONS }-tao_ls_monitor" \
    solve "$name" 1 --beta-search $search --jacobian-bound 0.995
  between "$(betav "$name")" 1.01 10 "$name: estimated beta"
  between "$(jacobian "$name" min)" 0.995 1 "$name: min det(grad(y))"
  between "$(jacobian "$name" max)" 1 1.00503 "$name: max det(grad(y))"
  between "$(lsgap "$name")" 0 1e-4 "$name: line search: objective near step 0 vs at the iterate"
  between "$(keptgrad "$name")" 0 1e-5 "$name: ||g|| of the convergence criteria vs the returned solution"
done
# the searches and the continuation also in beta-div (the weight of the penalty on div(v) of the
# default model): --beta-search binary-beta-div searches beta, then beta-div with beta fixed;
# --beta-div-target continues beta-div (from --beta-div-init, 1e-4) along with beta
# On this problem the bound is not reached, so beta-div goes down to --beta-div-min (1e-7). The
# last solve starts from a converged solution; its line search stops at a step below the bound
# (in single precision), which counts as converged because ||g|| is below the tolerance
# (previously "solver not converged" and exit code 3 on one rank).
# With a prefix as the value of -o, the files of the search are written with the prefix
# (previously not at all: into a folder named like the prefix).
name=solver-beta-search-beta-div
mkdir -p "$work/search"
solve $name 0.1 --beta-search binary-beta-div -o "$work/search/s_"               # 6.5e-5
for f in beta_search_jacobian.csv velocity_spectrum_analysis.csv parameter-continuation-estimated-beta.log; do
  written "$work/search/s_$f"
done
contains $name out "estimated regularization parameter beta-div="
between "$(betav $name)" 9.9e-5 1.01e-4 "$name: estimated beta (1e-4; previously 1.1e-5)"
between "$(betadiv $name)" 5e-8 2e-7 "$name: estimated beta-div"                 # 1e-7
between "$(jacobian $name min)" 0.1 1 "$name: min det(grad(y))"                  # 0.79
between "$(jacobian $name max)" 1 10 "$name: max det(grad(y))"                   # 1.53
between "$(keptgrad $name)" 0 1e-5 "$name: ||g|| of the convergence criteria vs the returned solution"
name=solver-beta-div-target
solve $name 0.01 --beta-target 1e-3 --beta-div-target 1e-5                       # 1.8e-3 to 2.0e-3
between "$(iterations $name)" 1 10 "$name: Gauss-Newton iterations"              # 5

# det(grad(y)) is 1 on average, so a bound >= 1 cannot be met: a usage error
run claire-jacobian-bound 2 claire --synthetic 0 --beta-search binary --jacobian-bound 1
contains claire-jacobian-bound err "must be in (0, 1)"

# The examples 3 to 5 of doc/README-RUNME.md on the example brains in doc/data (128 x 150 x 128;
# about 15 s on one rank, 45 s on two or four): the default settings, the binary search for beta
# and the parameter continuation. Each must converge, reduce the relative mismatch below a bound,
# keep det(grad(y)) in a range, and backtrack from the iterate in its line searches (they shorten
# the step, e.g., 16 times in the binary search; the objective is compared with that at the
# iterate only for steps below 1e-5). Measured values (1, 2 and 4 ranks) in the comments.
brains=$(cd "$(dirname "$0")/../doc/data" 2> /dev/null && pwd)
if [[ -r $brains/brain01.nii.gz && -r $brains/brain02.nii.gz ]]; then
  mkdir -p "$work/brains"
  # brain <name> <claire options...>
  brain() {
    local name=$1
    shift
    PETSC_OPTIONS="${PETSC_OPTIONS:+$PETSC_OPTIONS }-tao_ls_monitor" \
      run "$name" 0 claire -r "$brains/brain01.nii.gz" -t "$brains/brain02.nii.gz" \
      -o "$work/brains/$name-" --save jacobian "$@"
    contains "$name" out "solver converged"
    between "$(lsgap "$name")" 0 1e-4 "$name: line search: objective near step 0 vs at the iterate"
  }
  brain brains-default
  between "$(mismatch brains-default)" 0 0.1 "brains-default: relative mismatch"                 # 0.072
  # that of one rank, on any number of ranks (previously 7.193e-2 on 2 and 4 ranks; see claire-test)
  near "$(mismatch brains-default)" 7.23572e-2 7e-5 "brains-default: relative mismatch (1 rank: 7.23572e-2)"
  between "$(iterations brains-default)" 1 8 "brains-default: Gauss-Newton iterations"           # 4
  between "$(jacobian brains-default min)" 0.4 1 "brains-default: min det(grad(y))"             # 0.457
  between "$(jacobian brains-default max)" 1 4 "brains-default: max det(grad(y))"               # 3.24
  # .nii.gz files: the data are compressed in parallel, in gzip members of 4 MiB (12/2026;
  # previously one stream, by nifticlib on one thread). det(grad(y)) of 128x150x128 in float
  # (9.4 MiB): a header member and 3 data members; gzip reads the file, the data are complete,
  # and claire-tools reads back the values that claire reported
  det="$work/brains/brains-default-det-deformation-grad.nii.gz"
  written "$det"
  gzip -t "$det" 2> /dev/null
  check $? "${det#"$work"/}: not a valid gzip file"
  [[ $(gzip -dc "$det" | wc -c) -eq $((352 + 128*150*128*4)) ]]
  check $? "${det#"$work"/}: $(gzip -dc "$det" | wc -c) bytes decompressed, expected $((352 + 128*150*128*4))"
  run brains-default-det 0 claire-tools analyze --input "$det"
  near "$(sed 's/\x1b\[[0-9;]*m//g' "$logs/brains-default-det.out" | awk '$1 == "min" && $2 == "value" {print $3}' | tail -1)" \
       "$(jacobian brains-default min)" 1e-5 "brains-default: min det(grad(y)) read back from the file"
  near "$(sed 's/\x1b\[[0-9;]*m//g' "$logs/brains-default-det.out" | awk '$1 == "max" && $2 == "value" {print $3}' | tail -1)" \
       "$(jacobian brains-default max)" 1e-5 "brains-default: max det(grad(y)) read back from the file"
  if command -v python3 > /dev/null; then
    members=$(python3 -c 'import sys, zlib
data, n = open(sys.argv[1], "rb").read(), 0
while data:
    d = zlib.decompressobj(31); d.decompress(data); data, n = d.unused_data, n + 1
print(n)' "$det")
    between "$members" 4 4 "${det#"$work"/}: gzip members (the header, then 3 chunks of the data)"
  fi
  # the search with the previous default bound 0.25 reaches the bound (bisection on real images)
  brain brains-beta-search --beta-search binary --jacobian-bound 0.25
  between "$(betav brains-beta-search)" 5e-4 2e-3 "brains-beta-search: estimated beta"          # 1e-3
  between "$(jacobian brains-beta-search min)" 0.25 1 "brains-beta-search: min det(grad(y))"    # 0.48
  between "$(jacobian brains-beta-search max)" 1 4 "brains-beta-search: max det(grad(y))"       # 3.61 to 3.63
  between "$(keptgrad brains-beta-search)" 0 1e-5 "brains-beta-search: ||g|| of the convergence criteria vs the returned solution"
  # with the default bound 0.1, det(grad(y)) stays in [0.1, 10] down to the smallest beta, 1e-4
  brain brains-beta-search-default --beta-search binary
  between "$(betav brains-beta-search-default)" 9.9e-5 1.01e-4 "brains-beta-search-default: estimated beta"         # 1e-4
  between "$(jacobian brains-beta-search-default min)" 0.1 1 "brains-beta-search-default: min det(grad(y))"         # 0.551
  between "$(jacobian brains-beta-search-default max)" 1 10 "brains-beta-search-default: max det(grad(y))"         # 4.036
  between "$(mismatch brains-beta-search-default)" 0 0.012 "brains-beta-search-default: relative mismatch"         # 9.5e-3
  between "$(keptgrad brains-beta-search-default)" 0 1e-5 "brains-beta-search-default: ||g|| of the convergence criteria vs the returned solution"
  brain brains-beta-target --beta-target 7.75e-4
  between "$(mismatch brains-beta-target)" 0 0.03 "brains-beta-target: relative mismatch"       # 0.017
  between "$(iterations brains-beta-target)" 1 15 "brains-beta-target: Gauss-Newton iterations" # 8, 9
  between "$(jacobian brains-beta-target min)" 0.45 1 "brains-beta-target: min det(grad(y))"    # 0.57
  # identical images: the gradient is zero at the start, so the solver stops at once, converged
  # (previously "solver not converged" and exit code 3 with --beta-target and with
  # --stopping-criterion gradient-update-objective)
  for opt in target gradient-update-objective; do
    case $opt in
      target) opts=(--beta-target 1e-2) ;;
      *)      opts=(--stopping-criterion "$opt") ;;
    esac
    run "brains-identical-$opt" 0 claire -r "$brains/brain01.nii.gz" -t "$brains/brain01.nii.gz" "${opts[@]}"
    contains "brains-identical-$opt" out "solver converged"
  done
  # gradient-update-objective tests its criteria from the second iteration on: none are tested
  contains brains-identical-gradient-update-objective out "none tested"
  rm -f "$work/brains/"*.nii.gz
else
  echo "  note: doc/data/brain01.nii.gz and brain02.nii.gz not found; the registrations of the brains are skipped"
fi

# not available in the GPU build: a usage error, not an internal error
run claire-stokes 2 claire --synthetic 0 --regularization h1-seminorm-stokes
contains claire-stokes err "not available in the GPU build"
run claire-h3-norm 2 claire --synthetic 0 --regularization h3-norm
contains claire-h3-norm err "not available in the GPU build"
run claire-grid-cont 2 claire --synthetic 0 --grid-continuation
contains claire-grid-cont err "not available in the GPU build"
run claire-two-level 2 claire --synthetic 0 --preconditioner two-level
contains claire-two-level err "--preconditioner two-level is not available in the GPU build"
# --regularization-differentiation was removed (the regularization operators and their inverses are
# spectral; finite differences only for the first-order operators): accepted with a warning
run claire-regularization-differentiation 0 claire --synthetic 0 --grid-size 32 --regularization-differentiation finite
contains claire-regularization-differentiation err "--regularization-differentiation has no effect"

# ---------------------------------------------------------------------- claire-tools
vel=(--velocity-x1 "$work/new/velocity-field-x1.nii.gz" --velocity-x2 "$work/new/velocity-field-x2.nii.gz"
     --velocity-x3 "$work/new/velocity-field-x3.nii.gz")
velold=(-v1 "$work/new/velocity-field-x1.nii.gz" -v2 "$work/new/velocity-field-x2.nii.gz"
        -v3 "$work/new/velocity-field-x3.nii.gz")
image=$work/new/template-image.nii.gz

run tools-help 0 claire-tools --help
contains tools-help out "Usage: claire-tools <command> [options]"
run tools-commandhelp 0 claire-tools transport-image --help
contains tools-commandhelp out "Usage: claire-tools transport-image [options]"
contains tools-commandhelp out "claire-tools transport-image --input template.nii.gz"
run tools-typo 2 claire-tools defomation-fields
contains tools-typo err "did you mean deformation-fields?"
run tools-nosave 2 claire-tools deformation-fields "${vel[@]}" -o "$work/tools"
contains tools-nosave err "deformation-fields needs --save"
run tools-noinput 2 claire-tools transport-image "${vel[@]}"
contains tools-noinput err "(--input)"
# computed on the CPU only (in the GPU build, they used to stop with a CUDA error or a
# segmentation fault)
run tools-defgrad 2 claire-tools deformation-fields "${vel[@]}" -o "$work/tools" --save deformation-gradient
contains tools-defgrad err "--save deformation-gradient is not available in the GPU build"
run tools-jacobian-disp 2 claire-tools deformation-fields "${vel[@]}" -o "$work/tools" --save jacobian \
    --jacobian-from-displacement
contains tools-jacobian-disp err "--jacobian-from-displacement is not available in the GPU build"

# det(grad(y)) from the velocity: the same as claire's, with old and new names
run tools-jacobian 0 claire-tools deformation-fields "${vel[@]}" -o "$work/tools" --save jacobian
same "$work/new/det-deformation-grad.nii.gz" "$work/tools/det-deformation-grad.nii.gz"
run tools-jacobian-old 0 claire-tools "${velold[@]}" -x "$work/tools-old/" -detdefgrad
contains tools-jacobian-old err "give the command instead: claire-tools deformation-fields --save jacobian"
same "$work/tools/det-deformation-grad.nii.gz" "$work/tools-old/det-deformation-grad.nii.gz"

# transport an image, with old and new names; an option the command does not use is reported
run tools-transport 0 claire-tools transport-image --input "$image" "${vel[@]}" \
    --output-file "$work/tools/transported.nii.gz" --labels 1
contains tools-transport err "warning: --labels has no effect for transport-image"
written "$work/tools/transported.nii.gz"
run tools-transport-old 0 claire-tools "${velold[@]}" -ifile "$image" -xfile "$work/tools-old/transported.nii.gz" \
    -deformimage
same "$work/tools/transported.nii.gz" "$work/tools-old/transported.nii.gz"

# the folder of the output file must exist (12/2026); images of different sizes stop before the
# solve with exit code 2 (previously a PETSc error, exit code 1)
run tools-nofolder-file 2 claire-tools transport-image --input "$image" "${vel[@]}" --output-file "$work/nofolder/t.nii.gz"
contains tools-nofolder-file err "the output folder '$work/nofolder/' does not exist"

# a file that cannot be written stops with exit code 1 and the reason (12/2026; previously
# nifticlib printed an error, and the exit code was 0): a folder in place of the file, and a full
# disk (/dev/full, Linux) for .nii.gz and .nii (the data appended to the header of nifticlib). Every
# task knows the error, so the programs end MPI and exit with code 1 without MPI_Abort and print
# one line without PETSc's trace back (12/2026; with srun --mpi=pmi2, as the container images need,
# MPI_Abort gave exit code 143)
notrace() {
  ! grep -q "PETSC ERROR" "$logs/$1.err"
  check $? "$1: PETSc's trace back in $logs/$1.err (expected one line)"
}
mkdir -p "$work/unwritable/velocity-field-x1.nii.gz"
run claire-unwritable 1 claire --synthetic 0 --grid-size 16 --newton-max-iter 1 --save velocity -o "$work/unwritable"
contains claire-unwritable err "error: cannot write $work/unwritable/velocity-field-x1.nii.gz: Is a directory"
notrace claire-unwritable
if [[ -c /dev/full && -w /dev/full ]]; then
  mkdir -p "$work/full"
  ln -sf /dev/full "$work/full/velocity-field-x1.nii.gz"
  run claire-diskfull 1 claire --synthetic 0 --grid-size 16 --newton-max-iter 1 --save velocity -o "$work/full"
  contains claire-diskfull err "error: cannot write $work/full/velocity-field-x1.nii.gz: No space left on device"
  notrace claire-diskfull
  ln -sf /dev/full "$work/full/t.nii"
  run tools-diskfull 1 claire-tools transport-image --input "$image" "${vel[@]}" --output-file "$work/full/t.nii"
  contains tools-diskfull err "error: cannot write $work/full/t.nii: No space left on device"
  notrace tools-diskfull
fi
# an uncompressed .nii file holds the same bytes as the .nii.gz file decompressed
run tools-transport-nii 0 claire-tools transport-image --input "$image" "${vel[@]}" --output-file "$work/tools/transported.nii"
written "$work/tools/transported.nii"
cmp -s <(gzip -dc "$work/tools/transported.nii.gz") "$work/tools/transported.nii"
check $? "tools/transported.nii differs from tools/transported.nii.gz decompressed"

mkdir -p "$work/coarse"
run tools-coarse 0 claire-tools resample --input "$image" --grid-scale 0.5 -o "$work/coarse"
written "$work/coarse/resampled_template-image.nii.gz"
run claire-gridmismatch 2 claire -r "$image" -t "$work/coarse/resampled_template-image.nii.gz"
contains claire-gridmismatch err "the input images have different grid sizes"

# smoothing into an output folder (used to write to a doubled path)
run tools-smooth 0 claire-tools smooth --input "$image" --sigma 1 -o "$work/tools"
written "$work/tools/template-image_smooth.nii.gz"

# the transported image is not zero (in the GPU build, transport-image used to write zeros)
run tools-transport-stats 0 claire-tools analyze --input "$work/tools/transported.nii.gz"
max=$(awk '$1 == "max" && $2 == "value" {print $3; exit}' "$logs/tools-transport-stats.out")
near "${max:-0}" 1 0.1 "tools-transport-stats: maximum of the transported image"

# a registration of image files (on several ranks, the images used to be read as zeros)
mkdir -p "$work/files"
run claire-files 0 claire --reference "$work/tools/transported.nii.gz" --template "$image" \
    -o "$work/files" --save deformed-template
run claire-files-stats 0 claire-tools analyze --input "$work/files/deformed-template-image.nii.gz"
max=$(awk '$1 == "max" && $2 == "value" {print $3; exit}' "$logs/claire-files-stats.out")
near "${max:-0}" 1 0.1 "claire-files-stats: maximum of the deformed template image"
# scale continuation with image files (on several ranks, the solver used to be set up only during
# the first solve, and the first Hessian matvec stopped with an MPI error)
run claire-files-scale-cont 0 claire --reference "$work/tools/transported.nii.gz" --template "$image" \
    --scale-continuation
contains claire-files-scale-cont out "solver converged"
# --sigma: read for image files, but not with the scale continuation (its own widths)
run claire-files-sigma 0 claire --reference "$work/tools/transported.nii.gz" --template "$image" \
    --newton-max-iter 1 --sigma 2
! grep -q "has no effect" "$logs/claire-files-sigma.err"
check $? "claire-files-sigma: a warning for --sigma with image files"
run claire-files-scale-cont-sigma 0 claire --reference "$work/tools/transported.nii.gz" --template "$image" \
    --scale-continuation --newton-max-iter 1 --sigma 2
contains claire-files-scale-cont-sigma err "warning: --sigma has no effect with --scale-continuation"

# the other commands, into an output folder (resample and residual used to write to a doubled
# path)
mkdir -p "$work/synvel" "$work/resample"
run tools-synvel 0 claire-tools synthetic-velocity --grid-size 32 -o "$work/synvel"
for c in 1 2 3; do written "$work/synvel/velocity-field-x$c.nii.gz"; done
run tools-resample 0 claire-tools resample --input "$image" --grid-scale 0.5 -o "$work/resample"
written "$work/resample/resampled_template-image.nii.gz"
run tools-resample-vel 0 claire-tools resample "${vel[@]}" --grid-scale 2 -o "$work/resample"
for c in 1 2 3; do written "$work/resample/resampled_velocity-field-x$c.nii.gz"; done
run tools-residual 0 claire-tools residual --reference "$work/tools/transported.nii.gz" --template "$image" \
    -o "$work/tools"
written "$work/tools/residual.nii.gz"
run tools-error 0 claire-tools error --reference "$work/tools/transported.nii.gz" --template "$image"

# a missing output folder is an error before the command runs (12/2026; previously exit code 1
# when the file was written: the NIfTI library only prints a message)
run tools-nofolder 2 claire-tools synthetic-velocity --grid-size 32 -o "$work/missing/"
contains tools-nofolder err "the output folder '$work/missing/' does not exist"

# without PnetCDF, --format netcdf is a usage error
run tools-version 0 claire-tools --version
if ! grep -q PnetCDF "$logs/tools-version.out"; then
  run tools-netcdf 2 claire-tools convert --input "$image" --format netcdf -o "$work/tools"
  contains tools-netcdf err "--format netcdf needs a build with PnetCDF"
fi

# label maps (labels 0, 1, 2 by intensity), probability maps and Ravens maps; python3 (without
# NumPy) makes the label maps
nii() {
  python3 - "$@" <<'EOF'
import array, gzip, struct, sys

def read(path):
    raw = gzip.open(path).read() if path.endswith(".gz") else open(path, "rb").read()
    e = "<" if struct.unpack("<i", raw[:4])[0] == 348 else ">"
    if struct.unpack(e + "h", raw[70:72])[0] != 16:
        sys.exit(path + ": float32 image expected")
    offset = int(struct.unpack(e + "f", raw[108:112])[0])
    data = array.array("f", raw[offset:])
    if (e == "<") != (sys.byteorder == "little"):
        data.byteswap()
    return raw[:offset], e, data

def write(path, header, e, values):
    data = array.array("f", values)
    if (e == "<") != (sys.byteorder == "little"):
        data.byteswap()
    gzip.open(path, "wb").write(header + data.tobytes())

cmd, src = sys.argv[1], sys.argv[2]
header, e, data = read(src)
if cmd == "labels":    # nii labels <image> <label map>
    write(sys.argv[3], header, e, [0.0 if v < 0.25 else 1.0 if v < 0.6 else 2.0 for v in data])
elif cmd == "select":  # nii select <label map> <probability map> <label>
    k = float(sys.argv[4])
    write(sys.argv[3], header, e, [1.0 if v == k else 0.0 for v in data])
elif cmd == "mean":    # nii mean <image>
    print(sum(data) / len(data))
EOF
}
if command -v python3 > /dev/null; then
  lab=$work/labels
  mkdir -p "$lab"
  nii labels "$image" "$lab/template.nii.gz"
  nii labels "$work/tools/transported.nii.gz" "$lab/transported-image.nii.gz"
  # the transported label map agrees with the labels of the transported image
  run tools-labelmap 0 claire-tools transport-label-map --input "$lab/template.nii.gz" --labels 1,2 "${vel[@]}" \
      -o "$lab" --output-file transported.nii.gz --dice "$lab/transported-image.nii.gz"
  written "$lab/transported.nii.gz"
  dice=$(awk -F, '$1 == "union" {print $2}' "$lab/dice_post.csv" 2> /dev/null)
  near "${dice:-0}" 1 0.2 "tools-labelmap: Dice score of the labels (union)"
  # Ravens maps preserve the volume of each label
  run tools-ravens 0 claire-tools ravens-map --input "$lab/template.nii.gz" --labels 1,2 "${vel[@]}" \
      -o "$lab" --output-file ravens.nii.gz
  for k in 1 2; do
    nii select "$lab/template.nii.gz" "$lab/label$k.nii.gz" $k
    ravens=$lab/ravens-00$((k - 1)).nii.gz
    written "$ravens"
    [[ -s $ravens ]] && near "$(nii mean "$ravens")" "$(nii mean "$lab/label$k.nii.gz")" 0.01 \
        "tools-ravens: volume of label $k"
  done
  # transported probability maps keep their volume (the velocity is nearly divergence free)
  run tools-probmaps 0 claire-tools transport-probability-maps --input "$lab/label1.nii.gz" \
      --input "$lab/label2.nii.gz" "${vel[@]}" -o "$lab" --output-file prob.nii.gz
  for k in 1 2; do
    prob=$lab/prob-00$((k - 1)).nii.gz
    written "$prob"
    [[ -s $prob ]] && near "$(nii mean "$prob")" "$(nii mean "$lab/label$k.nii.gz")" 0.05 \
        "tools-probmaps: volume of probability map $k"
  done
else
  echo "  note: python3 not found; the label map tests are skipped"
fi

# NIfTI files as users have them (12/2026): data types, scaled values, several volumes, 2D, data
# that cannot be read, a different voxel size; python3 (without NumPy) writes them from $image
niiv() {
  python3 - "$@" <<'EOF'
import array, gzip, struct, sys

TYPES = {2: "B", 4: "h", 8: "i", 16: "f", 32: "f", 64: "d", 256: "b", 512: "H", 768: "I", 1024: "q", 1280: "Q"}

def read(path):
    raw = gzip.open(path).read() if path.endswith(".gz") else open(path, "rb").read()
    e = "<" if struct.unpack("<i", raw[:4])[0] == 348 else ">"
    dim = struct.unpack(e + "8h", raw[40:56])
    n = 1
    for k in range(1, dim[0] + 1):
        n *= dim[k]
    datatype = struct.unpack(e + "h", raw[70:72])[0]
    offset = int(struct.unpack(e + "f", raw[108:112])[0])
    data = array.array(TYPES[datatype])
    data.frombytes(raw[offset:offset + n * data.itemsize])
    if (e == "<") != (sys.byteorder == "little"):
        data.byteswap()
    return bytearray(raw[:offset]), e, datatype, data

def write(path, header, e, datatype, values, dims=None):
    data = array.array(TYPES[datatype], values)
    if (e == "<") != (sys.byteorder == "little"):
        data.byteswap()
    struct.pack_into(e + "hh", header, 70, datatype, 8 * data.itemsize * (2 if datatype == 32 else 1))
    if dims is not None:
        struct.pack_into(e + "8h", header, 40, *dims)
    gzip.open(path, "wb").write(bytes(header) + data.tobytes())

def readnc(path):
    # a NetCDF file in the classic formats (CDF-1, -2, -5; big-endian): the dimensions and the
    # values of the variable "data", without PnetCDF
    raw = open(path, "rb").read()
    if raw[:3] != b"CDF":
        raise SystemExit(path + ": not a NetCDF file")
    version = raw[3]
    nonneg = "q" if version == 5 else "i"
    pos = 4 + struct.calcsize(nonneg)
    def get(fmt):
        nonlocal pos
        value = struct.unpack_from(">" + fmt, raw, pos)[0]
        pos += struct.calcsize(fmt)
        return value
    def name():
        nonlocal pos
        n = get(nonneg)
        text = raw[pos:pos + n].decode()
        pos += (n + 3) // 4 * 4
        return text
    size = {1: 1, 2: 1, 3: 2, 4: 4, 5: 4, 6: 8, 7: 1, 8: 2, 9: 4, 10: 8, 11: 8}
    def attributes():
        nonlocal pos
        get("i")
        for _ in range(get(nonneg)):
            name()
            t = get("i")
            n = get(nonneg)   # before pos += (which reads pos before the call)
            pos += (n * size[t] + 3) // 4 * 4
    get("i")
    dims = [(name(), get(nonneg)) for _ in range(get(nonneg))]
    attributes()
    get("i")
    variables = {}
    for _ in range(get(nonneg)):
        vname = name()
        ids = [get(nonneg) for _ in range(get(nonneg))]
        attributes()
        t = get("i")
        get(nonneg)
        variables[vname] = ([dims[i] for i in ids], t, get("i" if version == 1 else "q"))
    shape, t, begin = variables["data"]
    n = 1
    for _, length in shape:
        n *= length
    values = array.array({5: "f", 6: "d"}[t])
    values.frombytes(raw[begin:begin + n * values.itemsize])
    if sys.byteorder == "little":
        values.byteswap()
    return version, shape, values

cmd, src = sys.argv[1], sys.argv[2]
if cmd == "cdf":         # niiv cdf <file.nc>: the version of the format (1, 2: 64-bit offsets, 5: 64-bit data)
    print(open(src, "rb").read(4)[3])
    sys.exit(0)
header, e, datatype, data = read(src)
dim = list(struct.unpack(e + "8h", header[40:56]))
top = max(max(abs(v) for v in data), 1e-12)
if cmd == "int64":       # niiv int64 <image> <out>: values 0..1000, 64-bit integers
    write(sys.argv[3], header, e, 1024, [round(1000 * v / top) for v in data])
elif cmd == "edge":      # niiv edge <image> <out> <uint8|float32>: 0 and 255 (sharp edges)
    write(sys.argv[3], header, e, 2 if sys.argv[4] == "uint8" else 16, [255 if v >= top / 2 else 0 for v in data])
elif cmd == "scaled":    # niiv scaled <image> <out>: int16 (0..1000) with scl_slope 2, scl_inter 10
    struct.pack_into(e + "ff", header, 112, 2.0, 10.0)
    write(sys.argv[3], header, e, 4, [round(1000 * v / top) for v in data])
elif cmd == "volumes":   # niiv volumes <image> <out>: two volumes
    dim[0], dim[4] = max(dim[0], 4), 2
    write(sys.argv[3], header, e, datatype, list(data) * 2, dim)
elif cmd == "flat":      # niiv flat <image> <out>: the first slice (2D)
    dim[3] = 1
    write(sys.argv[3], header, e, datatype, data[:dim[1] * dim[2]], dim)
elif cmd == "complex":   # niiv complex <image> <out>: complex64
    write(sys.argv[3], header, e, 32, [x for v in data for x in (v, 0.0)])
elif cmd == "truncated": # niiv truncated <image> <out>: the first half of the file
    raw = bytes(header) + data.tobytes()
    gzip.open(sys.argv[3], "wb").write(raw[:len(raw) // 2])
elif cmd == "spacing":   # niiv spacing <image> <out>: twice the voxel size along x
    pixdim = list(struct.unpack(e + "8f", header[76:108]))
    pixdim[1] *= 2
    struct.pack_into(e + "8f", header, 76, *pixdim)
    write(sys.argv[3], header, e, datatype, data)
elif cmd == "mask":      # niiv mask <image> <out>: float32, smooth, 1 in the center, 0 on the boundary
    import math
    n1, n2, n3 = dim[1], dim[2], dim[3]
    bump = lambda i, n: 0.5 * (1.0 - math.cos(2.0 * math.pi * i / n))
    write(sys.argv[3], header, e, 16, [bump(k % n1, n1) * bump(k // n1 % n2, n2) * bump(k // (n1 * n2), n3)
                                       for k in range(len(data))])
elif cmd == "geometry":  # niiv geometry <image> <out>: int16 (0..1000), scl_slope 2, scl_inter 10, voxel size
    # 1.5 x 0.8 x 2, rotated and shifted (qform and sform)
    struct.pack_into(e + "8f", header, 76, 1.0, 1.5, 0.8, 2.0, 0, 0, 0, 0)
    struct.pack_into(e + "ff", header, 112, 2.0, 10.0)
    struct.pack_into(e + "hh", header, 252, 1, 2)
    struct.pack_into(e + "6f", header, 256, 0.1, -0.2, 0.3, -90.0, -126.0, -72.0)
    struct.pack_into(e + "12f", header, 280, 1.4, 0.1, 0.0, -90.0, -0.1, 0.8, 0.05, -126.0, 0.0, 0.0, 2.0, -72.0)
    write(sys.argv[3], header, e, 4, [round(1000 * v / top) for v in data])
elif cmd == "offset":    # niiv offset <image> <out> <c>: int16, values 0..1000 plus c
    write(sys.argv[3], header, e, 4, [round(1000 * v / top) + int(sys.argv[4]) for v in data])
elif cmd == "clamped":   # niiv clamped <a> <b>: max |b - max(a, 0)|
    b = read(sys.argv[3])[3]
    print(max(abs(y - max(x, 0)) for x, y in zip(data, b)))
elif cmd == "compare":   # niiv compare <a> <b>: what differs (data type, scaling, voxel size, orientation, values)
    h2, e2, t2, d2 = read(sys.argv[3])
    def fields(h, e, t):
        return {"data type": t, "scaling": struct.unpack(e + "ff", h[112:120]),
                "voxel size": struct.unpack(e + "3f", h[80:92]),
                "orientation": struct.unpack(e + "hh", h[252:256]) + struct.unpack(e + "18f", h[256:328])}
    a, b = fields(header, e, datatype), fields(h2, e2, t2)
    diff = [k for k in a if a[k] != b[k]] + (["values"] if list(data) != list(d2) else [])
    print(", ".join(diff) if diff else "same")
elif cmd == "type":      # niiv type <image>: data type, scl_slope, scl_inter
    print(datatype, *struct.unpack(e + "ff", header[112:120]))
elif cmd == "range":     # niiv range <image>: smallest and largest value
    print(min(data), max(data))
elif cmd == "maxdiff":   # niiv maxdiff <uint8 image> <float image>: max |a - b rounded to 0..255|
    b = read(sys.argv[3])[3]
    print(max(abs(x - min(max(round(y), 0), 255)) for x, y in zip(data, b)))
elif cmd == "netcdf":    # niiv netcdf <image> <file.nc>: what differs (dimensions z, y, x; values)
    version, shape, values = readnc(sys.argv[3])
    dim = struct.unpack(e + "8h", header[40:56])
    expected = [("z", dim[3]), ("y", dim[2]), ("x", dim[1])]
    diff = ([] if shape == expected else ["dimensions %s, expected %s" % (shape, expected)]) + \
           (["values"] if list(data) != list(values) else [])
    print(", ".join(diff) if diff else "same")
EOF
}
if command -v python3 > /dev/null; then
  fmt=$work/formats
  mkdir -p "$fmt"
  # 64-bit integers (nibabel writes NumPy integer arrays so); previously not supported. The
  # output has the data type of the input
  niiv int64 "$image" "$fmt/int64.nii.gz"
  run img-int64 0 claire-tools transport-image --input "$fmt/int64.nii.gz" "${vel[@]}" -o "$fmt" \
      --output-file t-int64.nii.gz
  [[ $(niiv type "$fmt/t-int64.nii.gz" 2> /dev/null) == "1024 "* ]]
  check $? "img-int64: the output is not int64 ($(niiv type "$fmt/t-int64.nii.gz" 2>&1))"
  # an integer output is rounded and clamped to the range of its type: the interpolation
  # overshoots at sharp edges (below 0, above 255), which wrapped around in uint8 (-1 became 255)
  niiv edge "$image" "$fmt/edge-u8.nii.gz" uint8
  niiv edge "$image" "$fmt/edge-f32.nii.gz" float32
  run img-uint8 0 claire-tools transport-image --input "$fmt/edge-u8.nii.gz" "${vel[@]}" -o "$fmt" \
      --output-file t-u8.nii.gz
  run img-float32 0 claire-tools transport-image --input "$fmt/edge-f32.nii.gz" "${vel[@]}" -o "$fmt" \
      --output-file t-f32.nii.gz
  read -r lo hi <<< "$(niiv range "$fmt/t-f32.nii.gz" 2> /dev/null)"
  awk -v a="${lo:-0}" -v b="${hi:-0}" 'BEGIN {exit !(a < -0.5 || b > 255.5)}'
  check $? "img-float32: the transported edges do not overshoot (range $lo $hi); the uint8 check tests nothing"
  near "$(niiv maxdiff "$fmt/t-u8.nii.gz" "$fmt/t-f32.nii.gz" 2> /dev/null)" 0 1 \
      "img-uint8: largest difference to the float output (rounded, clamped to 0..255)"
  # the scaling of the input image (scl_slope, scl_inter) is not copied to the outputs in floating
  # point (the velocity, det(grad(y)), ...; here a transported probability map, with the same header)
  niiv scaled "$image" "$fmt/scaled.nii.gz"
  run img-scaled 0 claire-tools transport-probability-maps --input "$fmt/scaled.nii.gz" "${vel[@]}" -o "$fmt" \
      --output-file scaled.nii.gz
  [[ $(niiv type "$fmt/scaled-000.nii.gz" 2> /dev/null) == "16 1.0 0.0" ]]
  check $? "img-scaled: output: data type, scl_slope, scl_inter $(niiv type "$fmt/scaled-000.nii.gz" 2>&1), expected 16 1.0 0.0"
  # inputs that CLAIRE does not read: exit code 2 on every rank, with a message
  niiv volumes "$image" "$fmt/volumes.nii.gz"
  run img-volumes 2 claire-tools transport-image --input "$fmt/volumes.nii.gz" "${vel[@]}" -o "$fmt" --output-file t.nii.gz
  contains img-volumes err "has more than one volume"
  niiv flat "$image" "$fmt/flat.nii.gz"
  run img-2d 2 claire-tools transport-image --input "$fmt/flat.nii.gz" "${vel[@]}" -o "$fmt" --output-file t.nii.gz
  contains img-2d err "is not 3D"
  niiv complex "$image" "$fmt/complex.nii.gz"
  run img-complex 2 claire -r "$fmt/complex.nii.gz" -t "$image"
  contains img-complex err "which CLAIRE does not read"
  niiv truncated "$image" "$fmt/truncated.nii.gz"
  run img-truncated 2 claire -r "$fmt/truncated.nii.gz" -t "$image"
  contains img-truncated err "could not read the data of the image"
  # probability maps transported from uint8 masks are written in floating point (previously
  # uint8: the probabilities were cut to 0 or 1, and the volume of the map shrank)
  niiv edge "$image" "$fmt/mask-u8.nii.gz" uint8
  run img-probmap-uint8 0 claire-tools transport-probability-maps --input "$fmt/mask-u8.nii.gz" "${vel[@]}" -o "$fmt" \
      --output-file pm.nii.gz
  [[ $(niiv type "$fmt/pm-000.nii.gz" 2> /dev/null) == "16 "* ]]
  check $? "img-probmap-uint8: the output is not float32 ($(niiv type "$fmt/pm-000.nii.gz" 2>&1))"
  # claire-tools convert keeps the data type, the values and the header of the input (previously a
  # new header in float32, without the voxel size and the orientation)
  niiv geometry "$image" "$fmt/geometry.nii.gz"
  mkdir -p "$fmt/converted"
  run img-convert 0 claire-tools convert --input "$fmt/geometry.nii.gz" --format nifti -o "$fmt/converted"
  [[ $(niiv compare "$fmt/geometry.nii.gz" "$fmt/converted/geometry.nii.gz" 2>&1) == "same" ]]
  check $? "img-convert: differs from the input in: $(niiv compare "$fmt/geometry.nii.gz" "$fmt/converted/geometry.nii.gz" 2>&1)"
  # claire-tools smooth writes float32 with the voxel size and orientation of the input (previously
  # in the data type of the input: smoothed masks in uint8 were cut back to 0 or 1)
  run img-smooth 0 claire-tools smooth --input "$fmt/geometry.nii.gz" --sigma 1 -o "$fmt"
  [[ $(niiv type "$fmt/geometry_smooth.nii.gz" 2> /dev/null) == "16 1.0 0.0" ]]
  check $? "img-smooth: data type, scl_slope, scl_inter $(niiv type "$fmt/geometry_smooth.nii.gz" 2>&1), expected 16 1.0 0.0"

  # with PnetCDF (12/2026): NetCDF files (*.nc), read and written in parallel (each rank its part of
  # the grid). The variable "data" with the dimensions z, y, x and the values in the order of the
  # NIfTI file; the same results as with NIfTI files. On a grid of three different sizes, so that
  # swapped axes do not go unnoticed
  if grep -q PnetCDF "$logs/tools-version.out"; then
    nc=$work/netcdf
    mkdir -p "$nc/nii" "$nc/nc" "$nc/back" "$nc/reg-nii" "$nc/reg-nc"
    ncsame() {   # ncsame <name> <image> <file.nc>
      local d
      d=$(niiv netcdf "$2" "$3" 2>&1)
      [[ $d == same ]]
      check $? "$1: ${3#"$work"/} differs from ${2#"$work"/} in: $d"
    }
    run nc-images 0 claire --synthetic 0 --grid-size 32x24x16 --newton-rtol 1e-2 \
        --save template-image,reference-image -o "$nc/nii"
    for f in template-image reference-image; do
      run "nc-convert-$f" 0 claire-tools convert --input "$nc/nii/$f.nii.gz" --format netcdf -o "$nc/nc"
      ncsame "nc-convert-$f" "$nc/nii/$f.nii.gz" "$nc/nc/$f.nc"
    done
    # small files in CDF-2 (64-bit offsets; read by any NetCDF library), CDF-5 only from 4 GiB
    [[ $(niiv cdf "$nc/nc/template-image.nc" 2>&1) == 2 ]]
    check $? "nc-convert: format CDF-$(niiv cdf "$nc/nc/template-image.nc" 2>&1), expected CDF-2"
    # back to NIfTI: the same values (a NetCDF file has no voxel size and orientation)
    run nc-back 0 claire-tools convert --input "$nc/nc/template-image.nc" --format nifti -o "$nc/back"
    ncsame nc-back "$nc/back/template-image.nii.gz" "$nc/nc/template-image.nc"
    # a registration of NetCDF files, with NetCDF outputs: the same as with NIfTI files
    run nc-reg-nii 0 claire -r "$nc/nii/reference-image.nii.gz" -t "$nc/nii/template-image.nii.gz" \
        --newton-rtol 1e-2 --save velocity,deformed-template -o "$nc/reg-nii"
    run nc-reg-nc 0 claire -r "$nc/nc/reference-image.nc" -t "$nc/nc/template-image.nc" \
        --newton-rtol 1e-2 --save velocity,deformed-template --format netcdf -o "$nc/reg-nc"
    for f in velocity-field-x1 velocity-field-x2 velocity-field-x3 deformed-template-image; do
      ncsame nc-reg-nc "$nc/reg-nii/$f.nii.gz" "$nc/reg-nc/$f.nc"
    done
    # claire-tools with NetCDF inputs (the velocity and the image)
    run nc-transport 0 claire-tools transport-image --input "$nc/nc/template-image.nc" \
        --velocity-x1 "$nc/reg-nc/velocity-field-x1.nc" --velocity-x2 "$nc/reg-nc/velocity-field-x2.nc" \
        --velocity-x3 "$nc/reg-nc/velocity-field-x3.nc" --format netcdf -o "$nc/reg-nc" --output-file transported.nc
    run nc-transport-nii 0 claire-tools transport-image --input "$nc/nii/template-image.nii.gz" \
        --velocity-x1 "$nc/reg-nii/velocity-field-x1.nii.gz" --velocity-x2 "$nc/reg-nii/velocity-field-x2.nii.gz" \
        --velocity-x3 "$nc/reg-nii/velocity-field-x3.nii.gz" -o "$nc/reg-nii" --output-file transported.nii.gz
    ncsame nc-transport "$nc/reg-nii/transported.nii.gz" "$nc/reg-nc/transported.nc"
    # inputs that CLAIRE does not read: exit code 2, with a message
    cp "$nc/nii/template-image.nii.gz" "$nc/not-netcdf.nc"
    run nc-notnc 2 claire -r "$nc/not-netcdf.nc" -t "$nc/nc/template-image.nc"
    contains nc-notnc err "(not a NetCDF file?"
    run nc-cube 0 claire-tools convert --input "$image" --format netcdf -o "$nc"
    run nc-grids 2 claire -r "$nc/nc/reference-image.nc" -t "$nc/template-image.nc"
    contains nc-grids err "the input images have different grid sizes"
  fi
  [[ $(niiv compare "$fmt/geometry.nii.gz" "$fmt/geometry_smooth.nii.gz" 2>&1) == "data type, scaling, values" ]]
  check $? "img-smooth: differs from the input in: $(niiv compare "$fmt/geometry.nii.gz" "$fmt/geometry_smooth.nii.gz" 2>&1), expected data type, scaling, values"
  # the images that claire writes in the units of the input (template-image, reference-image,
  # deformed-template) are the inverse of the normalization of the input: for an image in
  # 100..1100 the input itself (previously 0..1100), for one in -100..900 the input with the values
  # below 0 set to 0, as in the solver (previously stretched). The same image as reference and
  # template, without smoothing: the solver does not change the images
  niiv offset "$image" "$fmt/plus100.nii.gz" 100
  run img-units-plus 0 claire -r "$fmt/plus100.nii.gz" -t "$fmt/plus100.nii.gz" --no-smoothing --newton-max-iter 1 \
      --save template-image,reference-image -o "$fmt/plus100-"
  for f in template-image reference-image; do
    [[ $(niiv compare "$fmt/plus100.nii.gz" "$fmt/plus100-$f.nii.gz" 2>&1) == "same" ]]
    check $? "img-units-plus: $f differs from the input in: $(niiv compare "$fmt/plus100.nii.gz" "$fmt/plus100-$f.nii.gz" 2>&1)"
  done
  niiv offset "$image" "$fmt/minus100.nii.gz" -100
  run img-units-minus 0 claire -r "$fmt/minus100.nii.gz" -t "$fmt/minus100.nii.gz" --no-smoothing --newton-max-iter 1 \
      --save template-image -o "$fmt/minus100-"
  between "$(niiv clamped "$fmt/minus100.nii.gz" "$fmt/minus100-template-image.nii.gz" 2> /dev/null)" 0 0 \
      "img-units-minus: largest difference of template-image to the input with the values below 0 set to 0"
  # claire-tools residual maps both images to [0,1] (min to 0, max to 1); previously an image whose
  # minimum was not 0 was only scaled (100..1100 became 0.1..1.1). The same image in 0..1000 and in
  # 100..1100: residual 1 (no difference) everywhere; previously 0.9
  niiv offset "$image" "$fmt/plus0.nii.gz" 0
  mkdir -p "$fmt/residual"
  run img-residual 0 claire-tools residual --reference "$fmt/plus100.nii.gz" --template "$fmt/plus0.nii.gz" -o "$fmt/residual"
  read -r lo hi <<< "$(niiv range "$fmt/residual/residual.nii.gz" 2> /dev/null)"
  between "$lo" 0.9999 1.0001 "img-residual: smallest value of the residual"
  between "$hi" 0.9999 1.0001 "img-residual: largest value of the residual"
  # the same grid, but another voxel size: a warning
  niiv spacing "$image" "$fmt/spacing.nii.gz"
  run img-spacing 0 claire -r "$image" -t "$fmt/spacing.nii.gz" --newton-max-iter 1
  contains img-spacing err "have the same grid size but different voxel sizes"
  # --mask weights the distance (12/2026): with ncc in the GPU build, the mask was not used
  # for the gradient and the Hessian (neither was set), and the scale and the distance were
  # computed from uninitialized values; with --scale-continuation, the mask was not used at all.
  # Images from files (a synthetic problem does not use the mask); a smooth mask, 1 in the center
  # and 0 on the boundary. With the mask, another solution than without. ncc with
  # --scale-continuation (also without a mask): the scale was computed from the images of the
  # first level only (the gradient of the later levels was too small to iterate), and the
  # distance of the smoothed images in single precision (it became negative)
  mkdir -p "$fmt/mask"
  run mask-images 0 claire --synthetic 0 --grid-size 32 --newton-max-iter 1 \
      --save template-image,reference-image -o "$fmt/mask"
  niiv mask "$fmt/mask/template-image.nii.gz" "$fmt/mask.nii.gz"
  for d in sl2 ncc; do
    for c in "" scale; do
      name=mask-$d${c:+-$c}
      reg=(claire -r "$fmt/mask/reference-image.nii.gz" -t "$fmt/mask/template-image.nii.gz" --distance "$d"
           ${c:+--scale-continuation})
      run "$name" 0 "${reg[@]}" --mask "$fmt/mask.nii.gz"
      run "$name-none" 0 "${reg[@]}"
      contains "$name" out "solver converged"
      contains "$name-none" out "solver converged"
      # with the mask 0.26 (sl2), 0.28 (ncc), 0.26 and 0.27 (scale); without 0.091, 0.096, 0.094
      # and 0.091 (previously, ncc with --scale-continuation: -2.8e-5 without, 0.99 with the mask)
      between "$(mismatch "$name")" 0 0.4 "$name: relative mismatch"
      between "$(mismatch "$name-none")" 0 0.2 "$name-none: relative mismatch"
      [[ -n $(mismatch "$name") && $(mismatch "$name") != "$(mismatch "$name-none")" ]]
      check $? "$name: the same relative mismatch with and without --mask ($(mismatch "$name"))"
    done
  done
else
  echo "  note: python3 not found; the tests of image formats are skipped"
fi

# ---------------------------------------------------------------------- claire-test, claire-benchmark
# (built with BUILD_TEST=yes)
if [[ -x $bin/claire-test && -x $bin/claire-benchmark ]]; then
  run test-version 0 claire-test --version
  contains test-version out "claire-test (CLAIRE)"
  run test-typo 2 claire-test regularizaton
  contains test-typo err "did you mean regularization?"
  run benchmark-help 0 claire-benchmark --help
  contains benchmark-help out "Usage: claire-benchmark <benchmark> [options]"
  # the FFT on a grid that the ranks do not divide evenly: the inverse of the forward FFT must
  # give the input (on several ranks, through the exchange between the ranks)
  run benchmark-fft 0 claire-benchmark fft --grid-size 30x24x20 --repeats 2
  contains benchmark-fft out "forward (r2c)"
  between "$(awk '/round trip/ {print $NF}' "$logs/benchmark-fft.out")" 0 1e-5 \
    "benchmark-fft: relative error of the round trip"

  # The same results on any number of ranks: the errors of the transport (forward with v and back
  # with -v) and of v at the departure points must be those of one rank (within 1%), also if the
  # ranks do not divide the grid evenly (30 planes on 4 ranks, 32 on 3). Previously, on several
  # ranks: cubic Lagrange instead of B-spline interpolation (1.7e-3 and 2.3e-3 on 32^3), and on
  # uneven x-slabs, points interpolated at wrong positions (errors of 0.25 and more).
  # checkvalue <name> <check>: the value of the claire-test check of run <name>
  checkvalue() {
    awk -v c="$2" 'index($0, c) && /\[(PASS|FAIL)\]/ {print $(NF-2); exit}' "$logs/$1.out"
  }
  for g in 32x32x32:7.832617e-4:1.158031e-3 30x32x32:7.968302e-4:1.140544e-3; do
    IFS=: read -r grid forward trajectory <<< "$g"
    run "test-forward-$grid" 0 claire-test forward --grid-size "$grid"
    near "$(checkvalue "test-forward-$grid" "forward solver: relative error")" "$forward" \
      "$(awk -v v="$forward" 'BEGIN {print v/100}')" "test-forward-$grid: transport error (1 rank: $forward)"
    run "test-trajectory-$grid" 0 claire-test trajectory --grid-size "$grid"
    near "$(checkvalue "test-trajectory-$grid" "trajectory: v at departure points")" "$trajectory" \
      "$(awk -v v="$trajectory" 'BEGIN {print v/100}')" "test-trajectory-$grid: error of v (1 rank: $trajectory)"
  done
fi

echo "command line test summary: $checks checks, $failures failed (logs in $logs)"
[[ $failures == 0 ]]
