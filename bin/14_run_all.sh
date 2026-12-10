#!/usr/bin/env bash
# Runs every arm of 14_ml_clozapine.py with N workers pulling from one job list.
# Resumable: repeats and permutation folds are checkpointed, and an arm whose
# result already exists with the requested permutations is skipped.
# Usage: bin/14_run_all.sh DATA_DIR OUT_DIR [N_WORKERS]
set -u
D=$1; O=$2; W=${3:-2}
B=$(cd "$(dirname "$0")" && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$O/logs"

# nperm target adjust kind model   (longest first)
JOBS="100 exposure cells cpg l2
100 days cells cpg ridge
100 exposure none cpg l2
20 exposure cells cluster l2
20 exposure cells cpg enet
20 days none cpg ridge
0 exposure cells cpg rf
100 exposure cells covariates l2
100 days cells covariates ridge"

arm() {  # nperm target adjust kind model
  local n=$1 target=$2 adjust=$3 kind=$4 model=$5
  local tag; [ "$kind" = covariates ] && tag="${target}__covariates__covariates__${model}" || tag="${target}__${adjust}__${kind}__${model}"
  local f="$O/arm__${tag}.json"
  if [ -f "$f" ] && python3 -c "import json,sys; sys.exit(0 if json.load(open('$f'))['n_perm']>=$n else 1)"; then return; fi
  python3 "$B/14_ml_clozapine.py" --data-dir "$D" --out-dir "$O" --target "$target" --adjust "$adjust" \
    --kind "$kind" --model "$model" --n-perm "$n" < /dev/null
}

worker() { local i=0
  while read -r n target adjust kind model; do
    i=$((i+1)); mkdir "$O/logs/lock_$i" 2>/dev/null || continue
    arm "$n" "$target" "$adjust" "$kind" "$model"
  done <<< "$JOBS"
}

rm -rf "$O"/logs/lock_*
for w in $(seq 1 "$W"); do worker >> "$O/logs/worker_$w.log" 2>&1 & done
wait
echo "all arms done" >> "$O/logs/worker_1.log"
rm -rf "$O"/logs/lock_*
