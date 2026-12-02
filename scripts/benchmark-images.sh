#!/usr/bin/env bash
# Registers images with claire and reports, for each run, the convergence, the mismatch,
# det(grad(y)), the Dice scores of label maps and the solver time; compares the results with a
# table of an earlier run (e.g., of the code before a change). See --help.
set -u

usage() {
  cat <<'EOF'
Usage: benchmark-images.sh [options] <reference> <template> [<template> ...]

Registers each template image to the reference image with claire and prints one row per run:
the exit code of claire, the Gauss-Newton iterations, Hessian matvecs and objective evaluations,
the relative mismatch and gradient, min and max det(grad(y)), the Dice scores before and after
the registration (with --labels) and the solver time. With --beta-search, the mismatch and the
gradient are those of the returned solution. Run it where the programs can use a GPU (e.g., in a
Slurm job). Keep the data, the outputs and the tables outside the repository.

Options:
  --bin <dir>               folder with claire and claire-tools [default: bin of this repository]
  --ranks <list>            numbers of MPI ranks, comma separated [default: 1]
  --launch <command>        starts a program on {n} ranks [default: mpirun -n {n}];
                            on Slurm: "srun --overlap -n {n} --mpi=pmix"
  --setting <name>=<opts>   a setting: its name and its claire options (split at spaces; not -o
                            or --save), e.g. --setting "rtol=--newton-rtol 1e-2"; repeatable
                            [default: one setting "default" with the default options]
  --labels <suffix>         label maps <image><suffix>.nii.gz next to the images (e.g., _seg):
                            the Dice scores of the labels 1 to the largest label of the label
                            map of the reference (union and mean over the labels)
  --out <dir>               folder for the outputs (logs, Dice scores; the images that claire
                            and claire-tools write are deleted) [default: $TMPDIR/claire-benchmark]
  --table <file>            write the results as a tab-separated table to <file>
  --baseline <file>         compare with a table written by --table (matched by setting, template
                            and ranks); exit code 1 if a run that converged in the baseline does
                            not converge, its mismatch is larger by a factor of more than
                            1 + <rel>, its union Dice score is smaller by more than <abs>, or its
                            min det(grad(y)) is not positive
  --mismatch-tolerance <rel>  [default: 0.01]
  --dice-tolerance <abs>    [default: 0.005]
  -h, --help                show this help

Exit codes: 0 success (and no regression against the baseline), 1 a regression against the
baseline, 2 invalid command line or a missing input.

Example (the build in ../claire-main as the baseline, then this build; 1 and 4 GPUs):
  s=scripts/benchmark-images.sh
  opts=(--ranks 1,4 --launch "srun --overlap -n {n} --mpi=pmix" --labels _seg
        --setting default= --setting "rtol=--newton-rtol 1e-2")
  $s "${opts[@]}" --bin ../claire-main/bin --table ~/main.tsv data/na01.nii.gz data/na0{2..5}.nii.gz
  $s "${opts[@]}" --baseline ~/main.tsv data/na01.nii.gz data/na0{2..5}.nii.gz
EOF
}

die() { echo "benchmark-images.sh: $1" >&2; exit 2; }

here=$(cd "$(dirname "$0")/.." && pwd)
bin=$here/bin
ranks=1
launch="mpirun -n {n}"
settings=()
suffix=
out=${TMPDIR:-/tmp}/claire-benchmark
table=
baseline=
tolm=0.01
told=0.005
images=()
while [[ $# -gt 0 ]]; do
  case $1 in
    -h|--help) usage; exit 0 ;;
    --bin|--ranks|--launch|--setting|--labels|--out|--table|--baseline|--mismatch-tolerance|--dice-tolerance)
      [[ $# -ge 2 ]] || die "$1 needs a value"
      case $1 in
        --bin) bin=$2 ;;
        --ranks) ranks=$2 ;;
        --launch) launch=$2 ;;
        --setting) [[ $2 == *=* && ${2%%=*} =~ ^[A-Za-z0-9_.-]+$ ]] ||
                     die "--setting needs <name>=<options>, e.g. \"rtol=--newton-rtol 1e-2\""
                   settings+=("$2") ;;
        --labels) suffix=$2 ;;
        --out) out=$2 ;;
        --table) table=$2 ;;
        --baseline) baseline=$2 ;;
        --mismatch-tolerance) tolm=$2 ;;
        --dice-tolerance) told=$2 ;;
      esac
      shift 2 ;;
    --*=*) set -- "${1%%=*}" "${1#*=}" "${@:2}" ;;
    -*) die "unknown option $1 (see --help)" ;;
    *) images+=("$1"); shift ;;
  esac
done
[[ ${#images[@]} -ge 2 ]] || die "give a reference and at least one template image (see --help)"
[[ ${#settings[@]} -gt 0 ]] || settings=("default=")
[[ $ranks =~ ^[1-9][0-9]*(,[1-9][0-9]*)*$ ]] || die "--ranks needs a list such as 1,4"
for p in claire claire-tools; do [[ -x $bin/$p ]] || die "$bin/$p not found (--bin)"; done
for f in "${images[@]}"; do [[ -r $f ]] || die "cannot read $f"; done
[[ -z $baseline || -r $baseline ]] || die "cannot read the baseline $baseline"
ref=${images[0]}
templates=("${images[@]:1}")
mkdir -p "$out" || die "cannot create $out"

# stem <file>: the name without the folder and the extension (.nii.gz, .nii, .nc)
stem() { local s=${1##*/}; s=${s%.gz}; echo "${s%.*}"; }
# labelmap <image>: its label map (with --labels), or nothing
labelmap() {
  [[ -n $suffix ]] || return 0
  local ext=.nii.gz f=$1
  [[ $f == *.nii.gz ]] || ext=.${f##*.}
  f=${f%"$ext"}$suffix$ext
  [[ -r $f ]] && echo "$f"
}
# on <ranks> <program> <args...>: start the program with the launch command
on() {
  local n=$1; shift
  # the launch command is split into words on purpose
  # shellcheck disable=SC2086
  ${launch//\{n\}/$n} "$@"
}

labels=
refseg=$(labelmap "$ref")
if [[ -n $suffix ]]; then
  [[ -n $refseg ]] || die "no label map of the reference ($(stem "$ref")$suffix next to it)"
  on 1 "$bin/claire-tools" analyze --input "$refseg" > "$out/analyze-labels.log" 2>&1 < /dev/null ||
    die "claire-tools analyze failed for $refseg (see $out/analyze-labels.log)"
  max=$(awk '$1 == "max" && $2 == "value" {printf "%d", $3 + 0.5; exit}' "$out/analyze-labels.log")
  [[ ${max:-0} -ge 1 ]] || die "no labels in $refseg"
  labels=$(seq -s, 1 "$max")
fi

# parse <claire log>: iterations hessian objective mismatch gradient detmin detmax time
# (iterations: summed over the levels of a continuation; mismatch and gradient: last row of the
# iteration table, or with --beta-search the last row of the solve of the returned solution: that
# of the estimated beta, or for binary-beta-div that of the estimated beta-div if the search for
# beta-div kept one; previously, for reduce and binary-beta-div, the last row of the last trial)
parse() {
  sed 's/\x1b\[[0-9;]*m//g' "$1" | awk '
    /^ *level [0-9]+ \( ?betav?=/ { b = $0; sub(/.*\( ?betav?=/, "", b); sub(/[;) ].*/, "", b); beta = b }
    /^ *level [0-9]+ \(beta\*=[^;]*; betaw=/ { b = $0; sub(/.*betaw=/, "", b); sub(/;.*/, "", b); beta = "w" b }
    /^  [0-9][0-9][0-9] [0-9][0-9][0-9][0-9] [0-9][0-9][0-9][0-9] / {
      it = $1 + 0; if (it < prev) total += prev; prev = it
      hess = $2 + 0; obj = $3 + 0; last = $5 " " $6; row[beta] = last
    }
    /estimated regularization parameter betav=/ { e = $0; sub(/.*betav=/, "", e); sub(/[ \t].*/, "", e); est = e }
    /estimated regularization parameter beta-div=/ { e = $0; sub(/.*beta-div=/, "", e); sub(/[ \t].*/, "", e); estw = e }
    /det\(grad\(y\)\) : \(min, mean, max\) = / {
      d = $0; sub(/.*= \(/, "", d); sub(/\).*/, "", d); gsub(/,/, " ", d); split(d, D, " ")
      dmin = D[1]; dmax = D[3]
    }
    /solver wall-clock time/ { t = $0; sub(/.*; */, "", t); sub(/\).*/, "", t); time = t }
    END {
      total += prev
      if (estw != "" && (("w" estw) in row)) last = row["w" estw]
      else if (est != "" && (est in row)) last = row[est]
      if (last == "") last = "- -"
      split(last, R, " ")
      printf "%d %d %d %s %s %s %s %s\n", total, hess, obj, R[1], R[2],
             (dmin == "" ? "-" : dmin), (dmax == "" ? "-" : dmax), (time == "" ? "-" : time)
    }'
}

# dice <csv> <union|mean>: the union Dice score, or the mean over the labels
dice() {
  [[ -r $1 ]] || { echo -; return; }
  awk -F, -v w="$2" '
    $1 == "union" { u = $2 }
    $1 ~ /^[0-9]+$/ && $2 == $2 + 0 { s += $2; k++ }
    END { if (w == "union") printf "%s\n", (u == "" ? "-" : sprintf("%.4f", u));
          else printf "%s\n", (k ? sprintf("%.4f", s/k) : "-") }' "$1"
}

result=$out/results.tsv
{
  on 1 "$bin/claire" --version 2> /dev/null < /dev/null | head -2 | sed 's/^/# /'
  printf '# reference %s\n' "$ref"
  printf 'setting\ttemplate\tranks\texit\titerations\thessian\tobjective\tmismatch\tgradient'
  printf '\tdetmin\tdetmax\tdicepre\tdicepost\tdicemean\ttime\n'
} > "$result"
fmt='%-10s %-10s %5s %4s %5s %5s %5s %9s %9s %9s %9s %7s %8s %8s %7s\n'
# sci <value> [format]: a number in the given format (default %.3e), or - if there is none
sci() { [[ $1 == - || -z $1 ]] && echo - || printf "${2:-%.3e}" "$1"; }
grep '^#' "$result"
# shellcheck disable=SC2059
printf "$fmt" setting template ranks exit iter hess obj mismatch gradient detmin detmax \
  dicepre dicepost dicemean time

for s in "${settings[@]}"; do
  sname=${s%%=*} sopts=${s#*=}
  for t in "${templates[@]}"; do
    tname=$(stem "$t") tseg=$(labelmap "$t")
    for n in ${ranks//,/ }; do
      dir=$out/$sname-$tname-n$n
      rm -rf "$dir"; mkdir -p "$dir"
      # shellcheck disable=SC2086
      on "$n" "$bin/claire" -r "$ref" -t "$t" -o "$dir/" --save velocity,jacobian $sopts \
        > "$dir/claire.log" 2>&1 < /dev/null
      rc=$?
      dpre=- dpost=- dmean=-
      if [[ -n $labels && -n $tseg && -r $dir/velocity-field-x1.nii.gz ]]; then
        on "$n" "$bin/claire-tools" transport-label-map --input "$tseg" --labels "$labels" \
          --velocity-x1 "$dir/velocity-field-x1.nii.gz" --velocity-x2 "$dir/velocity-field-x2.nii.gz" \
          --velocity-x3 "$dir/velocity-field-x3.nii.gz" -o "$dir/" --output-file labels.nii.gz \
          --dice "$refseg" > "$dir/tools.log" 2>&1 < /dev/null
        dpre=$(dice "$dir/dice_pre.csv" union)
        dpost=$(dice "$dir/dice_post.csv" union)
        dmean=$(dice "$dir/dice_post.csv" mean)
      fi
      rm -f "$dir"/*.nii.gz "$dir"/*.nii "$dir"/*.nc
      read -r it hess obj mis grad dmin dmax secs <<< "$(parse "$dir/claire.log")"
      printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$sname" "$tname" "$n" \
        "$rc" "$it" "$hess" "$obj" "$mis" "$grad" "$dmin" "$dmax" "$dpre" "$dpost" "$dmean" "$secs" \
        >> "$result"
      # after every run, so that a job that ends early (e.g., preempted) keeps the finished rows
      [[ -z $table ]] || cp "$result" "$table" || die "cannot write $table"
      # shellcheck disable=SC2059
      printf "$fmt" "$sname" "$tname" "$n" "$rc" "$it" "$hess" "$obj" "$(sci "$mis")" "$(sci "$grad")" \
        "$(sci "$dmin")" "$(sci "$dmax")" "$dpre" "$dpost" "$dmean" "$(sci "$secs" %.1f)"
    done
  done
done
status=0
if [[ -n $baseline ]]; then
  echo
  echo "compared with $baseline (iterations: difference; mismatch and time: ratio; Dice: difference)"
  awk -F'\t' -v tolm="$tolm" -v told="$told" '
    function num(x) { return x != "" && x != "-" }
    /^#/ || $1 == "setting" { next }
    NR == FNR { key = $1 "|" $2 "|" $3; for (i = 1; i <= NF; i++) B[key, i] = $i; have[key] = 1; next }
    {
      key = $1 "|" $2 "|" $3
      if (!(key in have)) { printf "%-10s %-10s %5s  no baseline\n", $1, $2, $3; next }
      why = ""
      # (the values are compared as numbers: + 0)
      if (B[key, 4] + 0 == 0 && $4 + 0 != 0) why = why sprintf(" exit code %s", $4)
      if (num($8) && num(B[key, 8]) && $8 + 0 > (B[key, 8] + 0)*(1 + tolm)) why = why " mismatch"
      if (num($13) && num(B[key, 13]) && $13 + 0 < B[key, 13] - told) why = why " Dice"
      if (num($10) && $10 + 0 <= 0) why = why " det(grad(y)) <= 0"
      mr = (num($8) && num(B[key, 8]) && B[key, 8] + 0 > 0) ? sprintf("%.4f", $8/B[key, 8]) : "-"
      dd = (num($13) && num(B[key, 13])) ? sprintf("%+.4f", $13 - B[key, 13]) : "-"
      tr = (num($15) && num(B[key, 15]) && B[key, 15] + 0 > 0) ? sprintf("%.2f", $15/B[key, 15]) : "-"
      printf "%-10s %-10s %5s  iter %+4d  mismatch x%s  Dice %s  time x%s  %s\n", $1, $2, $3,
             $5 - B[key, 5], mr, dd, tr, (why == "" ? "ok" : "REGRESSION:" why)
      if (why != "") bad = 1
    }
    END { exit bad }' "$baseline" "$result" || status=1
fi
exit $status
