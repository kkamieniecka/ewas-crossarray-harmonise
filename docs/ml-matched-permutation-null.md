# Matched five-repetition permutation null

The stage-12 (GSE142512) and stage-14 (GSE237561) runs scored every model over
five repetitions of participant-level five-fold cross-validation (fold seeds
1, 101, 201, 301, 401), but computed the 100-permutation null with the folds of
the first repetition only. Only the first repetition's score is then a valid
test statistic: a five-repetition mean varies less than one repetition, so
comparing it with a single-repetition null is not a valid test.

`bin/16_matched_null.py` runs the same 100 permutations (generated exactly as in
stages 12 and 14, `default_rng([1, 7, i])`) through the folds of repetitions
2 to 5; with the stored repetition-1 null this gives every permutation five
repetitions, like the observed model. `bin/17_summarise_matched_null.py` scores
the mean of the five repetition scores, and the score of the repetition-averaged
predictions, against the null of the same statistic:
p = (1 + #null >= observed) / 101.

Before the run, repetition 1 was recomputed and matched the stored values
exactly (GSE237561 exposure AUC 0.635, null 95th percentile 0.612, p = 0.030;
GSE142512 native p = 0.050, harmonised p = 0.119).

| Cohort | Model | First repetition p | Five-repetition mean | Matched null 95th pct | Matched p |
|---|---|---|---|---|---|
| GSE237561 | Exposure, L2, cell-adjusted | 0.030 | AUC 0.694 | 0.586 | 0.010 |
| GSE237561 | Duration, ridge, cell-adjusted | 0.020 | r 0.123 | 0.153 | 0.099 |
| GSE142512 | Native EPIC, L2, CpGs | 0.050 | AUC 0.656 | 0.606 | 0.020 |
| GSE142512 | Harmonised, L2, CpGs | 0.119 | AUC 0.639 | 0.601 | 0.030 |

The repetition-averaged statistic gives the same p in every arm. Exposure and
both GSE142512 panels pass; duration, significant on the first repetition alone,
does not.

Run: `bin/16_run_matched.sh CACHE_DIR` (two workers, 16 arm x repetition jobs,
resumable; about 6.3 h wall time on two cores), then
`python3 bin/17_summarise_matched_null.py CACHE_DIR`. Needs the repetition-1
null checkpoints written by `bin/12_run_all.sh` and `bin/14_run_all.sh`.
Results: `results/ml_matched_null/`.
