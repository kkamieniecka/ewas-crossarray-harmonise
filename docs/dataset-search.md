# Structured dataset search

The pipeline is validated on one dataset. That is defensible only if the search
behind the choice is recorded, so `bin/08_dataset_search.py` runs the search and
writes what it finds rather than asserting the conclusion.

Run on 2026-12-07: six queries against the GEO DataSets database through the
Entrez E-utilities returned **333 unique records**, of which **59 were human DNA
methylation series**.

```
python bin/08_dataset_search.py --out-dir results/dataset_search
```

| query | GEO records |
|---|---|
| `clozapine AND (methylation[All Fields] OR methylome[All Fields])` | 101 |
| `antipsychotic* AND (methylation[All Fields] OR methylome[All Fields])` | 5 |
| `schizophrenia AND methylation[All Fields] AND (longitudinal[All Fields] OR repeated[All Fields] OR "time point"[All Fields])` | 4 |
| `("treatment resistant schizophrenia"[All Fields] OR "treatment-resistant"[All Fields]) AND methylation[All Fields]` | 8 |
| `schizophrenia AND methylation[All Fields] AND blood[All Fields] AND "Homo sapiens"[Organism]` | 192 |
| `(HumanMethylation450[All Fields] OR 450K[All Fields]) AND (MethylationEPIC[All Fields] OR EPIC[All Fields]) AND (matched[All Fields] OR concordance[All Fields] OR comparison[All Fields])` | 28 |

Outputs: `results/dataset_search/queries.json` (the exact strings and counts),
`screened_hits.csv` (every human methylation series with its screening flags),
`eligibility.csv` (the decision table below).

## Eligibility criteria

Primary, for biological replication: human peripheral tissue on an Infinium
array, documented clozapine exposure, repeated measurements within participant,
participant identifiers and treatment timepoints, data publicly accessible.

Relaxed, for methodological validation: clozapine and psychiatric phenotype
dropped, because what the pipeline needs validating against is the **same
biological samples assayed on both array generations** — the contrast GSE237561
structurally cannot provide, since no subject there appears on both arrays.

## Decisions

| dataset | clozapine | longitudinal | platform | decision | reason |
|---|---|---|---|---|---|
| GSE237561 | Yes | Yes, 3 timepoints | 450K + EPIC | Included - primary dataset | The only public dataset meeting every primary criterion: documented clozapine exposure, repeated within-person measurements, participant identifiers and treatment timepoints. |
| GSE154566 | No | Yes, buccal at ages 5, 10 and 18 | 450K + EPIC | Included - methodological validation | 233 individuals have the identical age-18 blood sample assayed on both arrays (466 samples). Depositors also release shared-panel beta matrices normalised separately and together. |
| GSE142512 | No | Yes, 1-4 timepoints | 450K + EPIC | Assessed - not selected | No subject is assayed on both platforms (0 of 174), so platform and subject are confounded exactly as in GSE237561. |
| GSE197136 | Yes | No | EPIC | Assessed - not selected | Cross-sectional: all 32 deposited samples are clozapine-treated, with no repeated measures, no participant identifiers and no deposited treatment-naive comparison group. |
| GSE86829 / GSE86831 / GSE86832 | No | No | 450K + EPIC (+ WGBS) | Assessed - not selected | Matched material across platforms but only 15 profiles per array and no repeated measurements; GSE154566 provides the same contrast with 233 matched pairs. |
| GSE158716 | Yes (in vitro) | Exposure time 24 h / 96 h | Methylation array | Excluded | In vitro cell line model, not patient tissue; no clinical participants or treatment timepoints. |
| GSE88716 | Mentioned only | No | RRBS | Excluded | Sequencing-based brain methylomes; not array data and not comparable to the harmonised panel. |
| GSE111165 | No | No | 450K + EPIC | Excluded for validation | Within-individual brain-periphery comparison; relevant to the blood-as-surrogate limitation rather than to cross-array region detection. |
| GSE75073 / GSE92577 / GSE92579 / GSE95163 / GSE231532 / GSE271697 | No | No | 450K + EPIC | Excluded | Technical platform-validation series in unrelated tissues, with no longitudinal design. |

## Outcome

No second dataset satisfies every primary criterion. GSE237561 remains the only
public resource combining documented clozapine exposure, repeated within-person
methylation measurements, participant identifiers and treatment timepoints, so
its selection is a search result rather than an assumption. GSE197136 is the
only other clozapine methylation dataset in human blood and is cross-sectional.

For methodological validation the search found what the primary cohort lacks:
GSE154566 contains 233 individuals whose identical age-18 blood sample was
assayed on both arrays. That run is reported in
[`docs/external-validation-GSE154566.md`](external-validation-GSE154566.md).

GSE142512 was assessed and not selected: none of its 174 subjects is assayed on
both platforms, so it reproduces the confounding of the primary cohort rather
than resolving it.
