#!/usr/bin/env bash
# Runs every arm of 12_ml_strengthened.py with two workers pulling from one job
# list (longest jobs first), in two passes: pass 1 fits all arms without
# permutations so the main results exist early; pass 2 adds the permutation
# nulls. Both passes resume from checkpoints; an arm whose result already has
# the requested number of permutations is skipped.
# Usage: bin/12_run_all.sh DATA_DIR CELL_FILE OUT_DIR [N_WORKERS]
set -u
D=$1; CELLS=$2; O=$3; W=${4:-2}
B=$(cd "$(dirname "$0")" && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$O/logs"

# nperm-class panel kind model, longest first
#   P = primary (100 permutations), S = secondary (20), N = no permutation null
#   (elastic net and random forest: model fits dominate the cost, so these arms
#    report repeated-CV AUC with a participant-bootstrap interval only)
JOBS="P native cpg l2
N native cpg enet
P harmonised cpg l2
N harmonised cpg enet
S native cluster l2
S native_random_half cpg l2
S harmonised cluster l2
N native cpg rf
N harmonised cpg rf
P covariates cpg l2"

arm() {  # nperm panel kind model
  local n=$1 panel=$2 kind=$3 model=$4
  local tag; [ "$panel" = covariates ] && tag=covariates_only || tag="${panel}__${kind}__${model}"
  local f="$O/arm__${tag}.json"
  if [ -f "$f" ] && python3 -c "import json,sys; sys.exit(0 if json.load(open('$f'))['n_perm']>=$n else 1)"; then
    return; fi
  python3 "$B/12_ml_strengthened.py" --data-dir "$D" --cells "$CELLS" --out-dir "$O" \
    --panel "$panel" --kind "$kind" --model "$model" --n-perm "$n" < /dev/null
}

worker() {  # pass-label nP nS
  local lab=$1 nP=$2 nS=$3 i=0
  while read -r cls panel kind model; do
    i=$((i+1))
    mkdir "$O/logs/lock_${lab}_$i" 2>/dev/null || continue      # another worker took it
    case "$cls" in P) arm "$nP" "$panel" "$kind" "$model";; S) arm "$nS" "$panel" "$kind" "$model";;
                   *) arm 0 "$panel" "$kind" "$model";; esac
  done <<< "$JOBS"
}

rm -rf "$O"/logs/lock_*
PASSES=${PASSES:-"p1 0 0|p2 100 20"}
IFS='|' read -ra PASS_LIST <<< "$PASSES"
for pass in "${PASS_LIST[@]}"; do
  set -- $pass
  for w in $(seq 1 "$W"); do worker "$1" "$2" "$3" >> "$O/logs/worker_$w.log" 2>&1 & done
  wait
  echo "pass $1 done: primary $2 / secondary $3 permutations" >> "$O/logs/worker_1.log"
done
rm -rf "$O"/logs/lock_*
