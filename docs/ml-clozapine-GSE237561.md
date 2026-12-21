# Machine learning on the clozapine cohort: GSE237561

The stage-12 design (`ml-strengthened-GSE142512.md`) applied to the cohort the
thesis is about. GSE237561 deposits no clinical outcome: no response status,
PANSS score, dose or plasma level. What it does deposit is days on clozapine
for every sample, and 36 of its 38 participants have a pre-clozapine (day 0)
sample as well as on-drug samples (days 38 to 270). So two questions can be
asked, and treatment response cannot:

- **exposure (primary):** from blood methylation alone, can a person's
  on-clozapine samples be told apart from their own pre-clozapine sample, for
  people the model never saw?
- **days (secondary):** can the time on clozapine be predicted?

```
python bin/14_prepare_clozapine_inputs.py \
    --betas GSE237561_ProcessedData_LongitudinalClozapineNormalisedBetaMatrix.csv.gz \
    --samples results/GSE237561/gse237561_samples.csv --positions GPL13534_positions.csv.gz \
    --out-dir DATA_DIR
bin/14_run_all.sh DATA_DIR results/GSE237561/ml_clozapine 2
python bin/15_summarise_ml_clozapine.py --dir results/GSE237561/ml_clozapine
```

`gse237561_samples.csv` is the deposited GEO sample table (13 characteristics
plus GSM and Sentrix ids). The positions file is the GPL13534 platform table
(`ID`, `CHR`, `MAPINFO`). `14_prepare_clozapine_inputs.py` was checked to
regenerate byte-identical inputs to the ones the run used.

## Data

126 samples from 38 participants: 92 from 26 participants at King's on 450K,
34 from 12 at Utrecht on EPIC. The input is the depositors' normalised beta
matrix, 355,845 probes. That is not the thesis's own 422,898-probe harmonised
panel, and the difference should be stated where these results are quoted.
After the stage-12 probe filter (autosomal CpGs with a position, minus 3,157
gap-flagged probes), 344,098 remain.

## Design, and how it differs from stage 12

| Step | GSE237561 | Why |
|---|---|---|
| Unit of comparison | each participant against themselves: every feature centred on the participant's own mean over all their samples | between-person differences, array generation, site, chip and sex all drop out, as in the thesis model |
| Cells and smoking | within-person changes in the six deposited cell fractions (granulocytes as reference) and the smoking score regressed out inside each training fold ("adjusted"), or left in ("unadjusted") | clozapine itself shifts blood counts, so the two versions answer different questions: methylation beyond cell shifts, and the whole signal |
| Age | not adjusted | within a person, age rises exactly with time on clozapine; the two cannot be separated in this design |
| Selection | per participant: on-drug mean minus baseline residual, moderated one-sample t (exposure); pooled within-person correlation (days) | each person contributes one value, not one per blood draw |
| Score | within-person AUC: share of (baseline, on-drug) pairs inside held-out participants where the on-drug sample scores higher; within-person r for days | the question is about change within a person |
| Null | labels permuted within participant (which sample is the baseline; which days go with which sample), full nested procedure rerun | keeps each person's structure intact |
| Validation | nested grouped CV, 5 outer by 4 inner folds of participants, repeated 5 times; participant bootstrap (2,000) | as stage 12 |
| Batch check | 35 of 36 participants' baseline sample sits on the same chip as one of their own on-drug samples; all 14 chips hold both | chip batch cannot produce an on-versus-off classifier |

## Results

`results/GSE237561/ml_clozapine/ml_clozapine_results.csv`,
`ml_clozapine_difference_ci.csv`.

| Target and arm | Score of repeat-averaged predictions (95% CI) | Mean of 5 repeats (SD) | Permutation p |
|---|---|---|---|
| **Exposure, L2, cells adjusted** | **0.718 (0.589–0.833)** | 0.694 (0.051) | **0.010** (100) |
| Exposure, L2, unadjusted | 0.741 (0.631–0.847) | 0.736 (0.024) | 0.010 (100) |
| Exposure, CpG clusters, adjusted | 0.718 (0.600–0.826) | 0.694 (0.043) | 0.048 (20, floor) |
| Exposure, elastic net, adjusted | 0.765 (0.640–0.875) | 0.659 (0.025) | 0.048 (20, floor) |
| Exposure, random forest, adjusted | 0.741 (0.620–0.851) | 0.692 (0.039) | not run |
| Exposure, cells and smoking only | 0.600 (0.456–0.741) | 0.584 (0.069) | 0.178 (100) |
| Days, ridge, cells adjusted | r = 0.175 (−0.092 to 0.426) | 0.123 (0.110) | 0.178 (100) |
| Days, ridge, unadjusted | r = −0.095 (−0.318 to 0.143) | −0.062 (0.071) | 0.571 (20) |
| Days, cells and smoking only | r = −0.231 (−0.369 to −0.051) | −0.108 (0.127) | 0.812 (100) |

Exposure scores are within-person AUCs (0.5 = chance); days scores are
within-person correlations (0 = none). The p column tests the mean of the five
repeats against a null built on one split, which is conservative; the exact
repeat-1 test is in the results table as `p_repeat1` (0.030 for the primary
arm).

| Paired comparison, same participants | Difference (95% CI) |
|---|---|
| Methylation (adjusted) − cells and smoking only | +0.118 (−0.092 to +0.322) |
| Methylation (unadjusted) − cells and smoking only | +0.141 (−0.022 to +0.297) |
| Unadjusted − adjusted | +0.024 (−0.121 to +0.160) |
| CpG clusters − single CpGs | 0.000 (−0.092 to +0.095) |
| Elastic net − L2 | +0.047 (+0.011 to +0.093) |
| Random forest − L2 | +0.024 (−0.034 to +0.080) |

![clozapine prediction](../results/GSE237561/fig_ml_clozapine.png)

## What it shows

**Clozapine exposure leaves a detectable within-person methylation signature.**
With within-person changes in blood-cell composition and smoking removed, the
model ranks a held-out person's on-clozapine samples above their own
pre-clozapine sample in 72% of pairs (0.589–0.833), beating 100 within-person
permutations at p = 0.010. Every model family agrees (0.72 to 0.77).

**It is not just the blood-count change.** Cells and smoking alone reach 0.600
and do not beat their own null (p = 0.18). Adjusting for them costs almost
nothing (unadjusted minus adjusted +0.024, −0.121 to +0.160). The direct
comparison of methylation against cells alone (+0.118) has an interval that
includes zero at 36 informative participants, so "beyond cell composition"
rests on the permutation nulls, as in GSE142512.

**Time on clozapine is not predictable.** The adjusted ridge model's
within-person r of 0.175 has an interval spanning zero and an unstable first
repeat (0.317, then 0.06 to 0.11). The cells-only model is negatively
correlated, the known downward bias of cross-validated regression at this size,
and so the "methylation minus cells" difference for days is not interpreted.
What is detectable is the switch from off to on, not a dose-like accumulation
over 38 to 270 days.

**The signature is unstable**, as in GSE142512: Kuncheva 0.23 adjusted and 0.28
unadjusted across 25 training sets. 19 CpGs (adjusted) and 35 (unadjusted)
are in the top 1,000 of every fold; none is reported as a biomarker.

## What this does not establish

- **Response.** Nothing here predicts who responds to clozapine. That needs the
  linked outcomes, which GSE237561 does not deposit.
- **Drug versus time.** Every on-drug sample is also a later sample. Ageing of
  weeks to months, season and illness course after the switch change with
  clozapine exposure and cannot be separated from it without an untreated
  comparison group followed over the same interval.
- **Harmonisation cost.** Each participant was measured on one array, so the
  native-versus-shared panel comparison of GSE142512 has no analogue here.
- **Panel.** The depositors' 355,845-probe matrix, not the thesis's own
  422,898-probe harmonised panel.
