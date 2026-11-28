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

# a registration with the new names, and the same one with the old names; -o with an
# existing folder writes into it
new=(--synthetic 0 --grid-size 32 --newton-rtol 1e-2 --save velocity,jacobian,template-image)
old=(-synthetic 0 -nx 32 -opttol 1e-2 -velocity -detdefgrad -template)
run claire-new 0 claire "${new[@]}" -o "$work/new"
for f in velocity-field-x1 velocity-field-x2 velocity-field-x3 det-deformation-grad template-image; do
  written "$work/new/$f.nii.gz"
done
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
cp "$logs/claire-print.out" "$work/run.cfg"
run claire-config 0 claire --config "$work/run.cfg"
written "$work/cfg/velocity-field-x1.nii.gz"
[[ $reproducible == yes ]] && same "$work/new/velocity-field-x1.nii.gz" "$work/cfg/velocity-field-x1.nii.gz"

# --config: options after it override the file; the old -config: the file overrides them
printf -- '--beta 0.1   # from the file\n' > "$work/beta.cfg"
run claire-newconfig 0 claire --synthetic 0 --config "$work/beta.cfg" --beta 0.02 --print-config
contains claire-newconfig out "--beta 0.02"
run claire-oldconfig 0 claire --synthetic 0 -config "$work/beta.cfg" --beta 0.02 --print-config
contains claire-oldconfig out "--beta 0.1"
contains claire-oldconfig err "warning: -config is an old name"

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
solve solver-two-level   0.2 --preconditioner two-level        # 0.074
solve solver-h0          0.2 --preconditioner h0               # 0.075
solve solver-h0mg        0.2 --preconditioner h0mg             # 0.075
solve solver-symmg       0.2 --preconditioner symmg            # 0.076
solve solver-scale-cont  0.2 --scale-continuation              # 0.094
solve solver-beta-target 0.02 --beta-target 1e-3               # 0.0018

# --beta-search: the smallest beta for which det(grad(y)) stays in [b, 1/b] (default b = 0.25).
# On this problem det(grad(y)) stays near 1 (0.82 to 1.28), so the bound is not reached.
for search in binary reduce; do
  solve "solver-beta-search-$search" 0.1 --beta-search $search                # 5e-5, 1e-4
  contains "solver-beta-search-$search" out "estimated regularization parameter betav="
  between "$(jacobian "solver-beta-search-$search" min)" 0.25 1 "solver-beta-search-$search: min det(grad(y))"
  between "$(jacobian "solver-beta-search-$search" max)" 1 4 "solver-beta-search-$search: max det(grad(y))"
done

# betav <name>: the regularization parameter that the --beta-search run <name> estimated
betav() {
  sed -n 's/.*estimated regularization parameter betav=\([^ ]*\).*/\1/p' "$logs/$1.out" | tail -1
}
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
done
# det(grad(y)) is 1 on average, so a bound >= 1 cannot be met: a usage error
run claire-jacobian-bound 2 claire --synthetic 0 --beta-search binary --jacobian-bound 1
contains claire-jacobian-bound err "must be in (0, 1)"

# not available in the GPU build: a usage error, not an internal error
run claire-stokes 2 claire --synthetic 0 --regularization h1-seminorm-stokes
contains claire-stokes err "not available in the GPU build"
run claire-h3-norm 2 claire --synthetic 0 --regularization h3-norm
contains claire-h3-norm err "not available in the GPU build"
run claire-grid-cont 2 claire --synthetic 0 --grid-continuation
contains claire-grid-cont err "not available in the GPU build"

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

# smoothing into an output folder (used to write to a doubled path)
run tools-smooth 0 claire-tools smooth --input "$image" --sigma 1 -o "$work/tools"
written "$work/tools/template-image_smooth.nii.gz"

# the transported image is not zero (in the GPU build, transport-image used to write zeros)
run tools-transport-stats 0 claire-tools analyze --input "$work/tools/transported.nii.gz"
max=$(awk '$1 == "max" && $2 == "value" {print $3; exit}' "$logs/tools-transport-stats.out")
near "${max:-0}" 1 0.1 "tools-transport-stats: maximum of the transported image"

# a registration of image files (on several ranks, the images used to be read as zeros); with the
# default tolerance: on several ranks, the solver stalls near a relative gradient of 1.4e-2 for
# this problem (see doc/README-RUNME.md)
mkdir -p "$work/files"
run claire-files 0 claire --reference "$work/tools/transported.nii.gz" --template "$image" \
    -o "$work/files" --save deformed-template
run claire-files-stats 0 claire-tools analyze --input "$work/files/deformed-template-image.nii.gz"
max=$(awk '$1 == "max" && $2 == "value" {print $3; exit}' "$logs/claire-files-stats.out")
near "${max:-0}" 1 0.1 "claire-files-stats: maximum of the deformed template image"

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

# a file that cannot be written is an error (the NIfTI library only prints a message)
run tools-nofolder 1 claire-tools synthetic-velocity --grid-size 32 -o "$work/missing/"
contains tools-nofolder err "cannot write"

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

# ---------------------------------------------------------------------- claire-test, claire-benchmark
# (built with BUILD_TEST=yes)
if [[ -x $bin/claire-test && -x $bin/claire-benchmark ]]; then
  run test-version 0 claire-test --version
  contains test-version out "claire-test (CLAIRE)"
  run test-typo 2 claire-test regularizaton
  contains test-typo err "did you mean regularization?"
  run benchmark-help 0 claire-benchmark --help
  contains benchmark-help out "Usage: claire-benchmark <benchmark> [options]"
fi

echo "command line test summary: $checks checks, $failures failed (logs in $logs)"
[[ $failures == 0 ]]
