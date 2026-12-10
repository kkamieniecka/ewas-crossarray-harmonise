# External replication: GSE142512

The pipeline was developed on one dataset. This run puts it on another, with a
different disease, a different exposure and four times the participants, to
separate what is a property of the method from what was a property of
GSE237561.

Dataset: **GSE142512** (DAISY, type 1 diabetes), 395 peripheral blood samples
from 174 subjects, 184 on 450K and 211 on EPIC, ages 0.6 to 22.8 years, with a
balanced clinical outcome of 87 cases and 87 controls.

```
python bin/10_prepare_external_matrix.py --panel shared --out-dir results/GSE142512/harmonised_shared
python bin/04_dmr_ml.py --in-dir results/GSE142512/harmonised_shared \
    --out-dir results/GSE142512/dmr_shared --exposure age --exposure-scale 1 \
    --subject Subject_ID --array-col Array_Type --covars "" --n-perm 50 --n-boot 20 --perm-iter 400
python bin/11_ml_panel_comparison.py --data-dir data/GSE142512 \
    --meta gse142512_samples.csv --out-dir results/GSE142512/ml --n-perm 20
```

## Substitution, stated once

Stage 01 harmonises from IDATs with minfi. R and Bioconductor were unavailable
in the environment this ran in, so the depositors' normalised M-value matrices
were used and the harmonised panel taken as the intersection of probes present
in both platform matrices. `results/GSE142512/*/provenance.json` records this on
every output. It is the same operation applied to already-normalised input, and
it is not a rerun of stage 01.

The permutation budget was reduced from 200 replicates to 50 and ADMM
iterations for the null from 800 to 400 after a full-budget run exceeded an
hour. This coarsens the family-wise null; it does not touch the region calls.

## 1. What replicated

`results/GSE142512/dmr_shared/run_config.json`, `dmr_ml.csv`, `lambda_cv.csv`
against `results/GSE237561/method_comparison.csv`, `lambda_cv.csv`.

| | GSE237561 (clozapine) | GSE142512 (type 1 diabetes) |
|---|---|---|
| Participants | 38 | 174 (128 informative) |
| Harmonised probes | 422,898 | 325,071 |
| Exposure | days on clozapine per 100 days | age per year |
| Regions called | 207 | 13,013 |
| Regions at FWER 0.05 | 0 | 0 |
| Cross-array effect correlation (stage-04 estimator, each dataset's `dmr_ml.csv`) | 0.191 | 0.425 |
| Sign concordance (same estimator) | 64.7% | 82.3% |
| Penalty cross-validation | monotone, no interior optimum | monotone, no interior optimum |
| Permutation null, 95th pct max abs z | 5.99 | 50.55 |

**Cross-array agreement is positive in both cohorts, and stronger in the larger
one.** Computed with one estimator from each dataset's `dmr_ml.csv`
(`effect_450K` against `effect_EPIC` over all called regions): r = 0.191 with
64.7% sign concordance over 207 regions in GSE237561, and r = 0.425 with 82.3%
over 13,013 regions here. A larger cohort estimates each region more precisely,
which the GSE154566 calibration predicts. This is not one value reproduced.

*Correction.* An earlier version of this table paired 0.388 / 82.1% for
GSE237561 with 0.425 / 82.3% here. Those are two different estimators: 0.388 is
stage 06, which re-estimates both arrays from a shared per-probe fit so that
competing callers differ only in which units they select (the figure the thesis
reports); 0.425 is stage 04. Stage 06 could not be run on GSE142512 because it
needs the block stage and the legacy baseline, neither of which was computed
here. The like-for-like comparison is stage 04 in both, above.

**The penalty still has no interior optimum.** The cross-validation score falls
monotonically in both datasets, so the grid edge is selected in both. The curve
is flatter here, falling 0.0012 across the grid against 0.0756 in the clozapine
data.

## 2. What did not replicate

The permutation null is far wider here: the 95th percentile of max |z| is 50.55
against an observed 16.78, where the clozapine cohort gave 5.99. More
participants did not buy power. With a median of two visits per subject the
within-subject permutation has few distinct rearrangements available, and the
ones it has produce extreme contrasts. This is a limitation of the permutation
scheme on designs with few visits per person, not a property of the cohort.

## 3. Does harmonisation cost predictive signal?

> **Superseded as the primary analysis by
> [`ml-strengthened-GSE142512.md`](ml-strengthened-GSE142512.md)** (stage 12:
> confounders removed in-fold, participant-level selection, identical probe QC,
> five repeats, bootstrap intervals, 100 permutations). The stage-11 numbers
> below reproduce exactly and are kept as the original analysis. Stage 12 puts
> the cost at +0.023 AUC (95% CI −0.019 to +0.069).

`results/GSE142512/ml/ml_panel_comparison.csv`. The 211 EPIC samples from 90
participants are held fixed and the classifier trained twice, on the full
native EPIC panel and on the subset of those probes surviving the
450K/EPIC intersection. Whole participants are held out, feature selection runs
inside training folds, and 20 label permutations give each result a reference.

| Panel | Probes | Model | AUC (participant) | Null median | Permutation p |
|---|---|---|---|---|---|
| Native EPIC | 664,614 | Penalised logistic | 0.685 | 0.470 | 0.048 |
| Native EPIC | 664,614 | Random forest | 0.530 | 0.448 | 0.286 |
| Harmonised shared | 331,203 | Penalised logistic | 0.664 | 0.499 | 0.048 |
| Harmonised shared | 331,203 | Random forest | 0.580 | 0.499 | 0.190 |

Harmonisation discards 50.2% of probes and costs 0.021 AUC, which is smaller
than the spread of the null (95th percentile about 0.60 on both panels). The
linear model beats its null on both panels; p = 0.048 is the floor available
from 20 permutations and should be read as "no shuffled run reached the observed
value", not as a precise probability. The random forest beats nothing.

![external replication](../results/GSE142512/fig_external_replication.png)

## What this does not establish

The outcome is type 1 diabetes, not treatment response, and the cohort is
children and young adults rather than adults on clozapine. An AUC of 0.66 to
0.69 is a feasibility result about data processing, not a clinical predictor.
Nothing here supports a claim about predicting clozapine response, which cannot
be tested at all because GSE237561 carries no outcome labels.
