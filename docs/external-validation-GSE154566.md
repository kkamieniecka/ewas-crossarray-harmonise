# External validation of cross-array agreement: GSE154566

The pipeline's central claim is about combining two array generations. GSE237561
cannot test it directly: no subject there appears on both arrays, so cross-array
agreement is only reachable indirectly, by correlating effect estimates fitted
separately in the two cohorts (`cross_array_r` in stage 06). This run supplies
the direct contrast that cohort structurally lacks, and calibrates the indirect
measure against it.

Dataset: **GSE154566** (E-Risk longitudinal twin study). 233 individuals have the
identical age-18 blood sample assayed on **both** the 450K and the EPIC array,
released by the depositors on the shared 450K/EPIC probe panel and normalised
within platform. After dropping probes with any missing value, **318,576 probes**
remain, over 117 families containing 116 complete monozygotic pairs.

Reproduce with:

```
python bin/08_dataset_search.py --out-dir results/dataset_search
python bin/09_crossplatform_validation.py --data-dir data/GSE154566 \
    --out-dir results/GSE154566 --figure
```

Every number below is read back from `results/GSE154566/`; the file carrying
each one is named.

## 1. A sample still matches itself across a platform change

`identity_tracking.csv` — correlating each individual's 450K profile against
every individual's EPIC profile, over the most variable probes:

| probes | correct match, co-twins excluded | correct match, co-twins competing | AUC self vs unrelated | AUC self vs co-twin |
|---|---|---|---|---|
| 1,000 | 233/233 | 168/233 | 0.998 | 0.565 |
| 5,000 | 233/233 | 183/233 | 0.986 | 0.603 |
| 20,000 | 233/233 | 208/233 | 0.999 | 0.655 |
| 50,000 | 233/233 | 216/233 | 0.998 | 0.675 |
| 100,000 | 233/233 | 213/233 | 0.994 | 0.679 |
| 318,576 | 233/233 | 199/233 | 0.986 | 0.666 |

Against unrelated individuals the match is perfect at every panel size tested,
from 1,000 probes upward. Every failure is a confusion with a **monozygotic
co-twin**, and self-versus-co-twin discrimination stays near chance however many
probes are used. Identity on a methylation array is therefore genotype-driven,
which is the assumption stage 07 rests on when it uses 59 rs probes for
longitudinal sample tracking and refuses to read the same probes as
pharmacogenetic information.

## 2. The platform offset is systematic, and sits where variation does not

`probe_agreement_by_variability.csv`, `probe_agreement.csv.gz` — on the same
DNA, EPIC reads **-0.0333 beta** relative to 450K (median signed difference).
Median absolute difference is **0.0393**, and **37.5%** of probes differ by more
than 0.05 beta. Median per-probe correlation across the 233 individuals is only
0.190, but that is a variance effect rather than a measurement failure:

| between-individual SD of beta | probes | median cross-platform r | median absolute difference |
|---|---|---|---|
| 0 to 0.01 | 20,059 | 0.104 | 0.0210 |
| 0.01 to 0.02 | 92,768 | 0.086 | 0.0262 |
| 0.02 to 0.05 | 174,646 | 0.289 | 0.0516 |
| >0.05 | 31,103 | 0.857 | 0.0694 |

A probe that does not vary between people cannot correlate between platforms, so
correlation must be read against variability. Above SD 0.05 the platforms agree
closely. An offset of this size is exactly what the subject intercept absorbs in
the within-subject estimator, and exactly what a between-cohort contrast would
have mistaken for biology.

## 3. What the indirect cross-array measure is actually measuring

`effect_correlation_summary.csv` — the GSE237561 design is reproduced
deliberately: two disjoint, genetically independent groups (one individual per
family), one assigned to the 450K matrix and the other to EPIC, a per-probe sex
effect fitted separately in each, and the two effect vectors correlated. The
same split is then re-run with both groups drawn from the **same** platform,
which leaves sampling noise as the only difference.

Sized 100 splits at 26 against 12 individuals, matching the 26 and 12 subjects of
GSE237561:

| effect-size stratum | different platforms | same platform (450K) | same platform (EPIC) |
|---|---|---|---|
| top 1% of effects | 0.934 (SD 0.002) | 0.985 (SD 0.002) | 0.985 (SD 0.002) |
| 90th to 99th percentile | 0.829 (SD 0.021) | 0.842 (SD 0.023) | 0.851 (SD 0.020) |
| lower 90% (small effects) | 0.060 (SD 0.062) | 0.040 (SD 0.067) | 0.077 (SD 0.068) |

At half-cohort size (30 splits, ~116 per group) the same pattern holds with less
noise: 0.946 against 0.997 for the largest 1% of effects, and 0.246 against 0.215 for
the lower 90%.

Two things follow. For large effects the platform costs real but modest
agreement. For small effects — the regime a clozapine EWAS operates in — the
correlation between independently fitted effect vectors is low **whether or not
the platform changes**, so a low `cross_array_r` is not evidence of platform
incompatibility. The cross-array correlations reported for GSE237561, 0.353 to
0.756 with sign concordance 72.9% to 90.5%
(`results/GSE237561/method_comparison.csv`), sit well above what sampling noise
alone produces at that sample size.

![cross-platform validation](../results/GSE154566/fig_crossplatform_validation.png)

**Figure.** (a) Cross-platform correlation for self, monozygotic co-twin and
unrelated pairs, 50,000 most variable probes. (b) Median per-probe
cross-platform correlation by between-individual standard deviation. (c)
Correlation between half-cohort effect estimates, different against same
platform, sized to GSE237561.

## What this does not establish

The matched samples are age-18 blood from a twin cohort, not a treatment cohort,
and the longitudinal arm of GSE154566 is buccal tissue. Family structure is
handled by keeping whole families together in the half-cohort splits and by
drawing one individual per family in the sized splits; it is not modelled.
The exposure used for calibration is sex, chosen because it is strong and
reliably estimable at n = 12; the calibration therefore describes how effect
estimates of a given magnitude behave, not how clozapine effects behave.
