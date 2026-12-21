#!/usr/bin/env bash
# Two workers pull arm x repetition jobs (longest first); each job resumes from its checkpoint.
set -u
# usage: bin/16_run_matched.sh CACHE_DIR
CACHE="$1"
R="$(cd "$(dirname "$0")/.." && pwd)"
D="$R/results/ml_matched_null/checkpoints"; L="$R/results/ml_matched_null/logs"; mkdir -p "$D" "$L"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
JOBS="t1d_native 2
t1d_native 3
t1d_native 4
t1d_native 5
t1d_harmonised 2
t1d_harmonised 3
t1d_harmonised 4
t1d_harmonised 5
clz_exposure 2
clz_exposure 3
clz_exposure 4
clz_exposure 5
clz_days 2
clz_days 3
clz_days 4
clz_days 5"
rm -rf "$D"/lock_*
worker() { local i=0
  while read -r arm rep; do
    i=$((i+1)); mkdir "$D/lock_$i" 2>/dev/null || continue
    if [ -f "$D/${arm}__rep${rep}.done" ]; then continue; fi
    python3 "$R/bin/16_matched_null.py" "$CACHE" "$arm" "$rep" < /dev/null && touch "$D/${arm}__rep${rep}.done"
  done <<< "$JOBS"
}
worker > "$L/worker_1.log" 2>&1 &
worker > "$L/worker_2.log" 2>&1 &
wait
echo "all jobs finished"; ls "$D"/*.done | wc -l
