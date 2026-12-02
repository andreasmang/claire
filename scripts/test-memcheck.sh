#!/usr/bin/env bash
# Runs registrations, the outputs of claire and the unit tests under compute-sanitizer (the memory
# checker of CUDA): fails if a GPU kernel reads or writes outside its arrays. The other checks of
# the runs (exit codes, accuracy) are those of 'make test'; here only the memory errors count.
# Needs a GPU (the CUDA build). Run by 'make test-memcheck'.
#
# Usage: test-memcheck.sh <bin dir> [launch command]
#   e.g. test-memcheck.sh bin "srun --overlap -n 1 --mpi=pmix"
# The grids include 36x30x20, whose sizes are not multiples of the thread block sizes of the
# kernels (the threads outside the grid must not access memory). Logs go to <bin dir>/test-memcheck.
set -u

bin=${1:?usage: test-memcheck.sh <bin dir> [launch command]}
launch=${2:-}
logs=$bin/test-memcheck
rm -rf "$logs"
mkdir -p "$logs"

# compute-sanitizer: in the PATH, next to nvcc, or in $CUDA_DIR/bin
cs=$(command -v compute-sanitizer)
[[ -n $cs ]] || { nvcc=$(command -v nvcc) && [[ -x ${nvcc%/*}/compute-sanitizer ]] && cs=${nvcc%/*}/compute-sanitizer; }
[[ -n $cs || ! -x ${CUDA_DIR:-/nonexistent}/bin/compute-sanitizer ]] || cs=$CUDA_DIR/bin/compute-sanitizer
if [[ -z $cs ]]; then
  echo "test-memcheck.sh: compute-sanitizer not found (in the PATH, next to nvcc or in \$CUDA_DIR/bin)" >&2
  exit 2
fi

runs=0
failures=0
# memcheck <name> <program> <args...>: run it under the memory checker; fails if a kernel accessed
# memory outside its arrays (errors of CUDA API calls, e.g. the checks of a CUDA-aware MPI whether
# a buffer is on the GPU, are not reported)
memcheck() {
  local name=$1 prog=$2
  shift 2
  runs=$((runs + 1))
  if [[ ! -x $bin/$prog ]]; then
    failures=$((failures + 1))
    printf '  [FAIL] %s: %s not found\n' "$name" "$bin/$prog"
    return
  fi
  local start=$SECONDS
  # $launch is split into words on purpose (e.g., srun --overlap -n 1)
  # shellcheck disable=SC2086
  $launch "$cs" --tool memcheck --report-api-errors no --print-limit 20 "$bin/$prog" "$@" \
    > "$logs/$name.log" 2>&1 < /dev/null
  # one summary per rank; all must report 0 errors
  local summaries errors
  summaries=$(grep -c '========= ERROR SUMMARY' "$logs/$name.log")
  errors=$(awk '/========= ERROR SUMMARY/ { n += $4 } END { print n + 0 }' "$logs/$name.log")
  if [[ $summaries == 0 || $errors != 0 ]]; then
    failures=$((failures + 1))
    printf '  [FAIL] %s: %s memory errors (see %s)\n' "$name" \
      "$([[ $summaries == 0 ]] && echo "no summary," || echo "$errors")" "$logs/$name.log"
    grep -m 3 -A 1 'Invalid __' "$logs/$name.log" | sed 's/^/         /'
  fi
  printf '  %-28s %3d s\n' "$name" $((SECONDS - start)) >> "$logs/times.txt"
}

grid=(--grid-size 36x30x20)
# registrations: the default model and the other norms, NCC, the preconditioners, the continuations
memcheck claire-default            claire --synthetic 0 --grid-size 32
memcheck claire-default-36x30x20   claire --synthetic 0 "${grid[@]}"
memcheck claire-h1-seminorm        claire --synthetic 0 "${grid[@]}" --regularization h1-seminorm
memcheck claire-h2-seminorm        claire --synthetic 0 "${grid[@]}" --regularization h2-seminorm
memcheck claire-ncc                claire --synthetic 0 "${grid[@]}" --distance ncc
for pc in h0 h0mg symmg; do  # two-level: not available in the GPU build
  memcheck "claire-$pc"            claire --synthetic 0 "${grid[@]}" --preconditioner $pc
done
# finite differences (first-order derivatives) in the transport equations
memcheck claire-fd-pde             claire --synthetic 0 "${grid[@]}" --pde-differentiation finite
memcheck claire-fd-gradient        claire --synthetic 0 "${grid[@]}" --pde-differentiation finite-gradient
memcheck claire-scale-cont         claire --synthetic 0 "${grid[@]}" --scale-continuation
memcheck claire-beta-search        claire --synthetic 0 "${grid[@]}" --beta-search binary
memcheck claire-beta-target        claire --synthetic 0 "${grid[@]}" --beta-target 1e-3
# the outputs: transport of the template, det(grad(y)), the deformation map
mkdir -p "$logs/out"
memcheck claire-outputs            claire --synthetic 0 "${grid[@]}" -o "$logs/out/" \
  --save velocity,deformed-template,jacobian,deformation-map
rm -rf "$logs/out"

# the unit tests (their accuracy checks may fail on 36x30x20; only the memory errors count here)
if [[ -x $bin/claire-test ]]; then
  for t in interpolation forward trajectory gradient hessian regularization differentiation spectral \
           jacobian registration; do
    memcheck "test-$t" claire-test $t
  done
  for t in interpolation trajectory differentiation jacobian; do
    memcheck "test-$t-36x30x20" claire-test $t "${grid[@]}"
  done
else
  echo "  note: $bin/claire-test not found (build with BUILD_TEST=yes); the unit tests are skipped"
fi

echo "memory check summary: $runs runs, $failures failed (logs in $logs)"
[[ $failures == 0 ]]
