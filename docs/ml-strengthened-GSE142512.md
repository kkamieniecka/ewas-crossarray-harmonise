# Feature extraction and selection, strengthened: GSE142512

Stage 11 asked whether cross-array harmonisation costs a predictor anything and
answered with one cross-validation split per arm: participant AUC 0.685 on the
native EPIC panel and 0.664 on the harmonised panel. Its safeguards were sound
(whole participants held out, selection inside training folds, nested tuning,
a label-permutation null, scoring per participant). What it did not control is
what a reader would ask next: are the probes it selects methylation signal or
confounding, is selection pseudo-replicated by repeat visits, do the two panels
compete on equal terms, and how much of the 0.021 difference is the split.
Stage 12 answers those. Stage 11 stays in the repository unchanged and is
reproduced exactly inside this work (0.6849 and 0.6642).

Dataset: GSE142512 EPIC samples, 211 blood draws from 90 participants, 45 type 1
diabetes cases and 45 controls. Sex 25 female / 20 male among cases and 21 / 24
among controls; mean age 4.7 and 4.4 years; median 2 visits per participant in
both groups.

```
Rscript bin/12_cell_fractions.R DATA_DIR --export-ref
python bin/12_prepare_ml_inputs.py --data-dir DATA_DIR --meta gse142512_samples.csv \
    --epidish-ref DATA_DIR/epidish_centDHSbloodDMC.csv
Rscript bin/12_cell_fractions.R DATA_DIR
bin/12_run_all.sh DATA_DIR DATA_DIR/cell_fractions_epidish_rpc.csv results/GSE142512/ml_strengthened
python bin/13_summarise_ml_strengthened.py --dir results/GSE142512/ml_strengthened
```

`DATA_DIR` holds the two deposited M-value matrices and `GSE142512_family.soft.gz`
from GEO. `12_prepare_ml_inputs.py` was checked to regenerate byte-identical
inputs to the ones the run used.

## What changed, and why

| | Stage 11 | Stage 12 | Why |
|---|---|---|---|
| Probe QC | every deposited probe | autosomal `cg` probes with a GPL21145 position, minus 2,503 gap-flagged probes, identically on both panels | sex-chromosome, non-CpG and SNP-driven probes predict sex or genotype, not disease |
| Confounders | none | each probe regressed on age, sex and six EpiDISH blood-cell fractions, fitted in the training fold and applied to the held-out fold | a case/control difference in age or cell mix would otherwise be learned as "methylation" |
| Unit of selection | blood draw (F-test over samples) | participant (visits averaged first) | a participant with four visits counted four times |
| Ranking statistic | F-test | moderated t (empirical-Bayes variance, `ewasml._moderate_variance`) | stabler ranking with 70 participants and hundreds of thousands of probes |
| Feature sets | single CpGs | single CpGs, and co-methylation cluster means (the Chapter 3 rule, built in each training fold) | tests the framework's own unit of analysis as a feature |
| k grid | 1,000, 5,000 | 100, 500, 1,000, 5,000 | the earlier grid could not choose a small, sparse signature |
| Models | L2 logistic (lbfgs, 10,500 convergence warnings), random forest | L2 logistic (liblinear), elastic net (saga, l1_ratio 0.5), random forest, covariates-only baseline | no fit raised a convergence warning (0 of the 42,755 fits counted in the final runs) |
| Panel fairness | 664,614 vs 331,203 candidates | 650,965 vs 323,894 after identical QC, plus a random half of native (323,894) | separates "fewer probes" from "which probes" |
| Repeats | 1 split | 5 repeats of 5 × 4 nested grouped CV | one split moved AUC by up to ±0.04 |
| Uncertainty | none | participant-bootstrap 95% CI (2,000) per arm and for each paired difference | the headline difference had no interval |
| Permutation null | 20 (p floor 0.048) | 100 for the two primary arms and the baseline, 20 for cluster and random-half arms, none for elastic net and forest | a p of 0.05 needs more than 20 permutations to mean anything |
| Stability | not measured | Kuncheva index of the top-1,000 features across the 25 training folds; features selected in every fold | shows whether the signature is a signature |

Leakage is asserted, not assumed: in every outer and inner split the training
and test participants are disjoint, and the covariate fit, ranking and
clustering receive training rows only.

## Results

`results/GSE142512/ml_strengthened/ml_strengthened_results.csv`,
`ml_panel_difference_ci.csv`, `ml_feature_stability.csv`.

| Arm | Probes | AUC, mean of 5 repeats (SD) | AUC of repeat-averaged predictions (95% CI) | Permutation p |
|---|---|---|---|---|
| Native EPIC, L2, CpGs | 650,965 | 0.656 (0.032) | 0.675 (0.555–0.784) | 0.040 (100 perm.) |
| Harmonised, L2, CpGs | 323,894 | 0.639 (0.040) | 0.652 (0.529–0.764) | 0.040 (100 perm.) |
| Random half of native, L2, CpGs | 323,894 | 0.686 (0.045) | 0.718 (0.606–0.823) | 0.048 (20 perm., floor) |
| Native, L2, CpG clusters | 650,965 | 0.635 (0.033) | 0.663 (0.546–0.775) | 0.048 (20 perm., floor) |
| Harmonised, L2, CpG clusters | 323,894 | 0.664 (0.071) | 0.705 (0.594–0.807) | 0.095 (20 perm.) |
| Native, elastic net | 650,965 | 0.648 (0.038) | 0.676 (0.561–0.785) | not run |
| Harmonised, elastic net | 323,894 | 0.635 (0.045) | 0.663 (0.542–0.775) | not run |
| Native, random forest | 650,965 | 0.578 (0.045) | 0.595 (0.467–0.709) | not run |
| Harmonised, random forest | 323,894 | 0.538 (0.068) | 0.541 (0.408–0.665) | not run |
| Age, sex and cell fractions only | 0 | 0.548 (0.026) | 0.552 (0.431–0.673) | 0.168 (100 perm.) |

**Reading the permutation p.** The null is built on repeat 1's folds. The
column above tests the mean of the five repeat AUCs against that single-split
null; averaging narrows the null's spread, so this p is conservative. The exact
like-for-like test (repeat 1 against the null) gives p = 0.050 native
(AUC 0.636) and 0.119 harmonised (AUC 0.594, the lowest of its five repeats);
both are in the results table as `p_repeat1`.

| Paired comparison, same 90 participants | AUC difference (95% CI) |
|---|---|
| **Native − harmonised, L2 CpGs (primary)** | **+0.023 (−0.019 to +0.069)** |
| Native − harmonised, elastic net | +0.012 (−0.031 to +0.058) |
| Native − harmonised, CpG clusters | −0.041 (−0.094 to +0.010) |
| Native − harmonised, random forest | +0.054 (+0.008 to +0.100) |
| Native − random half of native | −0.042 (−0.089 to +0.002) |
| Random half − harmonised | +0.065 (+0.011 to +0.124) |
| Native L2 − covariates only | +0.123 (−0.069 to +0.311) |
| CpG clusters − single CpGs, native | −0.012 (−0.050 to +0.027) |

![strengthened comparison](../results/GSE142512/fig_ml_strengthened.png)

## What it shows

**The methylation signal survives confounder control, modestly.** With age,
sex and blood-cell composition removed inside every fold, the linear models
reach participant AUC 0.65 to 0.68 and beat a 100-permutation null at p = 0.04.
Age, sex and cell fractions alone sit at 0.55 and do not beat their own null
(p = 0.17). The direct paired comparison of methylation against the covariates
(+0.12, interval −0.07 to +0.31) is too wide to separate them at 90
participants; the case for "methylation adds signal" rests on the permutation
nulls, not on that interval.

**The cost of harmonisation is small and its interval spans zero.** The primary
difference is +0.023 AUC (−0.019 to +0.069), close to stage 11's 0.021, now
with an interval that bounds the cost at about 0.07 AUC. Elastic net agrees
(+0.012). With cluster features the harmonised panel does slightly better. Only
the random forest's difference excludes zero, and the forest is at chance on
both panels, so it says nothing about harmonisation.

**Which probes may matter more than how many.** A random half of the native
panel, the same size as the harmonised panel, did better than both
(0.718). Nine of the 11 probes the native model selected in every one of 25
training folds are EPIC-only. Together these suggest that EPIC-only content
carries some of the signal, and that doubling the number of candidates also
dilutes the ranking, so the two effects roughly cancel in the native-versus-
harmonised comparison. This rests on one random half and eight unadjusted
intervals, so it is a hypothesis for the discussion, not a finding.

**The signature is unstable.** The Kuncheva index of the top-1,000 features
across folds is 0.23 to 0.27 (0 is chance agreement, 1 identical), the tuned k
ranges from 100 to 5,000 between folds, and single splits move AUC by up to
±0.04. That is what a weak, distributed signal looks like at this sample size,
and it is why no individual CpG is reported as a biomarker.

**Cluster features did not help.** Co-methylation cluster means performed like
single CpGs (−0.012, −0.050 to +0.027). The framework's unit of analysis is
justified by region detection (Chapter 4), not by prediction.

## Departures from the approved plan

- Published SNP and cross-reactive probe masks could not be downloaded in the
  environment this ran in; the gap-hunting filter replaced them, identically
  on both panels.
- Elastic net uses saga at tolerance 1e-3 (default 1e-4): at 1e-4 single fits
  took up to 26 s and the two arms would have taken about ten hours.
  Convergence was still checked on every fit; none failed.
- Elastic net and random forest arms have no permutation null. Their model fits
  dominate the cost, and the cloud machine restarted every 20 to 30 minutes.
  They are reported with bootstrap intervals only.
- The permutation null was computed by `fast_null`, which processes each of
  the 25 label-free training sets once and reuses it for every permutation. It
  was checked against the full nested loop on two permutations: identical
  predictions, zero difference.

## What this does not establish

The outcome is type 1 diabetes in children and young adults, not clozapine
response. An AUC of 0.65 to 0.68 with intervals reaching 0.53 is a feasibility
result about processing, not a clinical predictor. Clozapine response cannot be
tested at all, because GSE237561 deposits no outcome labels.
