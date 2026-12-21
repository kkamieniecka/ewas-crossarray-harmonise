# ewas-crossarray-harmonise

[![ci](https://github.com/kkamieniecka/ewas-crossarray-harmonise/actions/workflows/ci.yml/badge.svg)](https://github.com/kkamieniecka/ewas-crossarray-harmonise/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Nextflow](https://img.shields.io/badge/nextflow-DSL2-23aa62.svg)](https://www.nextflow.io/)

Reproducible cross-array harmonisation and region detection for **longitudinal
EWAS** combining Illumina HumanMethylation450 (450K) and MethylationEPIC data.

This extends the EWASGalaxy tool suite (Murat *et al.*, bioRxiv 2019,
doi:10.1101/553784) in two ways:

1. a harmonisation stage that keeps each array in its **native probe space**
   until QC is complete, then merges only through `minfi::combineArrays()`;
2. **replacements for sections 2.6 and 2.7** of Aryee *et al.*
   (*Bioinformatics* 2014;30:1363), whose fixed-gap clustering, fixed-span
   loess smoothing and free permutation are not valid on a harmonised,
   repeated-measures design.

The legacy path is run on the *identical* harmonised matrix, so the change is
measured rather than asserted.

## Documentation

| | |
|---|---|
| [`docs/design-rationale.md`](docs/design-rationale.md) | why the pipeline is shaped this way — the confounding, what is estimable, what harmonisation costs. **Start here.** |
| [`docs/methods.md`](docs/methods.md) | formal methods, written to be usable as a manuscript methods section |
| [`docs/installation.md`](docs/installation.md) | containers, conda, and the Apple Silicon route |
| [`docs/parameters.md`](docs/parameters.md) | every parameter, with the default that actually runs |
| [`docs/results-GSE237561.md`](docs/results-GSE237561.md) | validation run: 126 arrays, 38 subjects, two cohorts across both array generations |
| [`docs/figure1-report.md`](docs/figure1-report.md) | the probe-spacing baseline, the exact clustering call, and where each published figure comes from |
| [`docs/figure1-legend.md`](docs/figure1-legend.md) | Figure 1 legend and alt-text description |
| [`docs/star-allele-coverage.md`](docs/star-allele-coverage.md) | why no star allele is callable, measured against the shared panel rather than argued |
| [`docs/stage07-group-definition.md`](docs/stage07-group-definition.md) | what the gap partition is, and why it is not the beta-threshold classes |
| [`docs/equivalence-4000-probes.md`](docs/equivalence-4000-probes.md) | the R and Python cores compared on the seeded fixture, and what that does and does not establish |
| [`docs/regenerating-harmonised-matrix.md`](docs/regenerating-harmonised-matrix.md) | rebuilding `harmonised.rds` from the IDATs: recorded parameters, requirements, measured timings |
| [`docs/rebuild-and-maxgap.md`](docs/rebuild-and-maxgap.md) | the rebuild as performed and verified, and bumphunter at maxGap 300, 500 and 1000 with 95% intervals |
| [`docs/dataset-search.md`](docs/dataset-search.md) | the structured GEO search behind the choice of dataset: six queries, 333 records, and the eligibility decision for every candidate |
| [`docs/external-validation-GSE154566.md`](docs/external-validation-GSE154566.md) | cross-array agreement measured directly on 233 individuals assayed on **both** arrays, and the calibration of the indirect `cross_array_r` statistic against it |
| [`docs/external-replication-GSE142512.md`](docs/external-replication-GSE142512.md) | the pipeline run on an independent cohort: what replicated, what did not, and whether harmonisation costs a predictor anything |
| [`docs/ml-clozapine-GSE237561.md`](docs/ml-clozapine-GSE237561.md) | the same design on the clozapine cohort: on- versus pre-clozapine within each person, and days on drug; no response labels exist |
| [`docs/ml-strengthened-GSE142512.md`](docs/ml-strengthened-GSE142512.md) | the predictor comparison with confounders removed in-fold, participant-level selection, five repeats, bootstrap intervals and 100 permutations: what harmonisation costs, with an interval |
| [`CHANGELOG.md`](CHANGELOG.md) | version history and known limitations |

## The design constraint that drives everything

In a two-cohort 450K + EPIC study, **every Sentrix chip is nested entirely
within one array type**, so array type is perfectly collinear with cohort *and*
with chip. No design matrix can separate them, and adding `Array_Type` as a
covariate produces a rank-deficient design.

What *is* estimable is the **within-subject** change over the exposure: each
subject sits wholly on one array, so a subject intercept absorbs array, cohort
and chip together, exactly, and the exposure coefficient is identified from
repeated visits of the same person. Every downstream stage is built on that
contrast, and three consequences are enforced in code rather than left to the
user — only time-varying covariates are usable, permutation shuffles the
exposure only among visits of the same subject, and cross-validation holds out
whole subjects.

## What harmonisation actually costs

Measured directly from the two GEO platform manifests (`GPL13534`,
`GPL21145`):

| | probes |
|---|---|
| shared by CpG name | 454,181 |
| 450K only | 31,396 |
| EPIC only | 413,745 |

For the 454,181 shared probes, Infinium design type, both probe sequences,
colour channel and hg19 position are **100 % concordant**. Every single
`AddressA_ID` differs, so an address-level join returns nothing — the
intersection must be on CpG name.

**Harmonisation costs probe content, not chemistry.** No shared probe changes
design type, so no type-I/II re-typing correction is required and BMIQ is off
by default rather than mandatory. But the content it costs is not evenly
distributed, and that is what breaks the legacy region and block finders:

* **Spacing.** On the harmonised autosomal set the median inter-probe gap is
  335 bp and only **48.2 %** of neighbouring pairs fall within 300 bp — the
  `clusterMaker` default. A cluster becomes a property of the array panel
  rather than of the locus.
* **Open sea.** **78.2 %** of EPIC-only probes are open sea against **36.4 %**
  of shared probes. Harmonisation discards 323,589 EPIC open-sea probes,
  leaving 162,471 shared autosomal ones — so open sea is the content that
  differs *most* between arrays, and it is exactly what block finding relies
  on.

## What replaces sections 2.6 and 2.7

### §2.6 — bump hunting → `bin/04_dmr_ml.R` (or `.py`)

| minfi 2.6 | why it fails here | replacement |
|---|---|---|
| `clusterMaker(maxGap = 300)` | clusters follow the panel, not the locus (only 48 % of gaps ≤ 300 bp after harmonisation) | probes joined only when **close *and* co-methylated** in within-subject residuals |
| `loessByCluster`, fixed span | a span in *probes* treats a 50 bp and a 50 kb step as equal neighbours; returns a curve with no breakpoints | **weighted total-variation denoising** with an `exp(-d/decay)` fusion penalty — piecewise-constant, so breakpoints are explicit; smoothness by held-out-**subject** CV |
| permute the design column freely | destroys within-subject pairing and, because subject/cohort/chip/array are nested, manufactures between-array contrasts no real reassignment could produce | **within-subject permutation**; the legacy scheme is available via `--also-naive-perm` purely to quantify its mis-calibration |
| a single FWER per region | — | FWER **plus** stability selection over subject subsamples, **plus** cross-array generalisation |

Stage 04 ships in **both R and Python**, with identical flags and proved
equivalent function by function (`tests/test_equivalence.R`: effects agree to
1e-16, identical cluster ids, identical segmentation and region boundaries).
R is the default because the rest of the suite is R; `--dmr_impl python` runs
the other one, which is how the agreement is re-checked on real data. See
docs/design-rationale.md §7 for what the port cost and the three defects it
exposed.

### §2.7 — block finding → `bin/05_blocks_hsmm.R` (or `.py`)

| minfi 2.7 | why it fails here | replacement |
|---|---|---|
| `cpgCollapse`, 500 bp gap / 1500 bp width | open sea is the least comparable content across arrays, so fixed-width units depend on which array a sample came from | clusters formed where open-sea probes are close **and** co-methylated, restricted to probes **both** arrays carry |
| `blockFinder`: ≥250 kb loess, threshold the curve | boundaries are resolution-limited (the paper says so) and carry no confidence measure | **3-state distance-aware HMM** (hypo/neutral/hyper) with `A(d) = e^{-d/L} I + (1-e^{-d/L}) 1π'`; emissions carry each cluster's own SE; posterior decoding gives soft boundaries and a per-block posterior |

## Validation run

Stage 05 also ships in **both R and Python** with identical flags. The
Baum-Welch fit uses no random numbers, so unlike stage 04 the two agree
*exactly* rather than in distribution: same clusters, same blocks, same
boundaries, posteriors to 5e-16 (`tests/test_stage05_equivalence.py` runs both
drivers end to end and compares every output file). R is the default;
`--blocks_impl python` runs the other one.

Full record in [`docs/results-GSE237561.md`](docs/results-GSE237561.md); tables
and logs under [`results/GSE237561/`](results/GSE237561/).

![legacy versus replacement on the identical harmonised matrix](docs/figures/fig_method_comparison.png)

On GSE237561 (126 arrays, 38 subjects, 26 on 450K and 12 on EPIC, no subject
or chip spanning both):

| | bumphunter (2.6) | TV + within-subject perm |
|---|---|---|
| units called | 214 | 207 |
| median width / probes | 1 bp / 1 | 84 bp / 3 |
| cross-array *r* (shared estimator) | 0.397 | 0.388 |
| cross-array sign concordance | 0.729 | **0.821** |

`clusterMaker` at its default returns 220,883 clusters over 422,898 probes —
median one probe per cluster — so more than half of `bumphunter`'s "regions"
are single probes and it is not aggregating at all on this panel. The
replacement attains the same cross-array correlation on 3-probe regions, with
better sign concordance.

Isolating the permutation scheme on the identical observed statistic, the null
95th percentile of max |z| is 5.99 under within-subject permutation and 6.28
under the free bumphunter-style scheme: the legacy scheme is mis-calibrated in
the **conservative** direction here, costing power rather than creating false
positives.

**Two negatives, recorded rather than buried.** No region or block reaches
FWER ≤ 0.05 by any of the four methods, and one probe reaches FDR < 0.05 —
expected with 38 subjects. And cross-validation finds no interior smoothness
optimum on this panel; the region set is invariant across the whole range
tested, so it does not affect the result. Both are written up in §7–8 of the
results document.

## Layout

```
ewas-crossarray-harmonise/
├── main.nf                       Nextflow DSL2 workflow
├── nextflow.config               resources, conda/docker/singularity, test profile
├── bin/
│   ├── 01_harmonise.R            IDAT -> harmonised beta/M (+ float64 export)
│   ├── 02_probe_model.R          repeated-measures probe-level effects
│   ├── 03_baseline_bumphunter.R  LEGACY §2.6/§2.7, same matrix
│   ├── 04_dmr_ml.R               §2.6 replacement (default)
│   ├── 04_dmr_ml.py              §2.6 replacement, Python twin (--dmr_impl python)
│   ├── 05_blocks_hsmm.R          §2.7 replacement (default)
│   ├── 05_blocks_hsmm.py         §2.7 replacement, Python twin (--blocks_impl python)
│   ├── 06_compare.py             controlled old-vs-new benchmark
│   ├── ewasml.R                  numerical core, R
│   └── ewasml.py                 numerical core, Python
├── pkg/crossarrayEWAS/           R package built from bin/ewasml.R (0.99.0)
├── pkg/R-src/classes.R           class entry points, hand-written, copied in
├── pkg/tests-src/                tests for the hand-written layer
├── pkg/vignettes-src/            vignette source, copied in
├── tools/build_pkg.py            generates that package from the core
├── tools/run_checks.sh           R CMD check + BiocCheck on the generated package
├── tests/test_ewasml.py          numerical property checks (Python core)
├── tests/test_equivalence.R      R core must reproduce the Python core exactly
├── tests/test_stage05_equivalence.py   the two stage-05 drivers, end to end
├── tests/gen_equivalence_fixtures.py   generates those inputs and references
├── galaxy/                       Galaxy wrappers, shared macros, .shed.yml
│                                 (published separately, see below)
├── conf/                         conda specs + source-install script
├── docs/                         methods, rationale, parameters, results
├── figures/                      manuscript figure scripts (read results, never rerun a stage)
├── results/GSE237561/            validation tables, run records, logs
└── data/sample_sheets/           the validation run's sample sheet
```

## Quickstart

```bash
nextflow run . -profile docker \
    --sheet      data/sample_sheets/sample_sheet_GSE237561.csv \
    --idat_dir   data/idat \
    --probe_map  crossarray_probe_map.csv.gz \
    --exposure   days_on_clozapine \
    --subject    Subject_ID \
    --outdir     results
```

`-profile test` runs the same graph with 10 permutations and no legacy baseline
as a smoke test — every process including the comparison, whose table then
carries the replacement methods only. It reduces the resampling counts, not the
data, so it still needs the full IDAT set (~40 min for GSE237561 on 8 cores). Every stage is also runnable standalone as an ordinary
`Rscript`/`python` command with `--help`. See
[`docs/installation.md`](docs/installation.md) for the conda and Apple Silicon
routes, and [`docs/parameters.md`](docs/parameters.md) for the sample-sheet
columns and every parameter.

Raw data are not committed. The validation run uses
[GSE237561](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE237561); the
sample sheet in `data/sample_sheets/` maps its GSM accessions to subjects,
visits and array types.

## Tests

```bash
python tests/test_ewasml.py
```

17 property checks on simulated data, each stating the property and its
tolerance so a failure localises to one estimator: recovery of a known effect
under a deliberately huge array offset nested within subject, annihilation of
a time-invariant covariate, variance-moderation shrinkage, TV recovery of a
piecewise-constant track, the flat limit as the penalty grows, structural and
calibration checks on the within-subject permutation, HMM block recall and
state ordering, and co-methylation clustering behaviour.

CI additionally runs `planemo lint` on all three Galaxy wrappers and
`planemo test` on the two that carry tests, checks that every macro token a
tool references is defined, and that all four Nextflow profiles resolve.

## The R package

`pkg/crossarrayEWAS` is the numerical core as an installable package, so the
Galaxy wrappers and the Nextflow stages can depend on a version instead of
vendoring `bin/ewasml.R`. It is **generated**, not maintained by hand:
`tools/build_pkg.py` splits the core into `R/`, copies every function body
verbatim and rewrites only the comment above it into roxygen form.

```bash
python3 tools/build_pkg.py
Rscript -e 'roxygen2::roxygenise("pkg/crossarrayEWAS", clean = TRUE)'
bash tools/run_checks.sh          # R CMD check, then BiocCheck
Rscript tests/test_pkg_identity.R # package bodies still match bin/ewasml.R
```

At 0.99.0 it exports 22 functions with manual pages and 179 `testthat`
expectations, carries a vignette that recovers planted signals from a
simulated two-array cohort, and passes `R CMD check` — vignette rebuild
included — with no errors, warnings or notes. `BiocCheck` is down to one
error, the maintainer's support-site registration, which no build can supply.
`docs/bioconductor-gaps.md` lists every item the checkers reported and who has
to resolve it; `docs/bioconductor-submission.md` is the route to a submission —
the 2026 BiocContributions/R-universe process, and why the package needs its
own repository named `crossarrayEWAS`, which `tools/sync-to-pkg-repo.sh`
publishes to:

```bash
tools/sync-to-pkg-repo.sh /path/to/crossarrayEWAS [remote]
```

Four of those exports are not generated. `pkg/R-src/classes.R` takes a
`SummarizedExperiment` — or a `GenomicRatioSet`, which extends one — into
`fit_within()` via `fit_within_se()`, reads probe coordinates with
`probe_coords()`, applies genomic order once with `sort_probes()`, and turns
region and block calls into `GRanges` with `as_granges()`. It cannot be
generated from the core: the core is base R plus limma so the stage drivers
can source it in an environment with no Bioconductor stack, which is also why
`SummarizedExperiment` and `GenomicRanges` are `Suggests` behind
`requireNamespace()` guards rather than `Imports`, and why these are plain
functions rather than S4 methods. Its tests live beside it in
`pkg/tests-src/`; both directories are copied into the generated tree
verbatim.

Edit the core, never `pkg/crossarrayEWAS/R/`; the class layer in
`pkg/R-src/` and its tests in `pkg/tests-src/`; and the vignette in
`pkg/vignettes-src/`, never `pkg/crossarrayEWAS/vignettes/`:
`tests/test_pkg_identity.R` runs in CI and fails if the core and the package
have diverged, and everything in the generated tree is overwritten on the next
`tools/build_pkg.py`.

`bin/04_dmr_ml.R` and `bin/05_blocks_hsmm.R` use the installed package when
there is one and source `bin/ewasml.R` when there is not, recording which as
`core_source` in the stage's run record — so a bare checkout still runs, and a
conda environment does not need the core file beside the driver. To install it:

```bash
R CMD INSTALL pkg/crossarrayEWAS                    # from a checkout
conda build conf/conda-recipe/r-crossarrayewas      # as a conda package
```

The conda recipe is `noarch: generic` (the package is pure R) and named
`r-crossarrayewas`, not `bioconductor-crossarrayewas`, because bioconda
reserves that prefix for packages in a Bioconductor release and generates
those recipes itself. The Galaxy wrappers do **not** yet require the package —
a requirement that resolves in no channel would break every user's dependency
resolution — so they keep vendoring the core until it is published.
`docs/bioconductor-gaps.md` records the exact switch and what unblocks it.

## The Galaxy tools

The wrappers in `galaxy/` are developed here and published as a standalone,
Tool Shed-installable suite at
[bioinfbrad/ewas-crossarray-harmonise](https://github.com/bioinfbrad/ewas-crossarray-harmonise),
which vendors the drivers this repository keeps in `bin/` and is refreshed from
a checkout of this repository by its own `sync-from-pipeline.sh`. Edit the
wrappers here; sync there.

## Citing

If you use this pipeline, cite it via [`CITATION.cff`](CITATION.cff) and cite
the two works it builds on:

* Murat K, Grüning B, Poterlowicz PW, Westgate G, Tobin DJ, Poterlowicz K.
  EWASGalaxy: a tools suite for population epigenetics integrated into Galaxy.
  *bioRxiv* 2019. doi:10.1101/553784
* Aryee MJ, Jaffe AE, Corrada-Bravo H, Ladd-Acosta C, Feinberg AP, Hansen KD,
  Irizarry RA. Minfi: a flexible and comprehensive Bioconductor package for the
  analysis of Infinium DNA methylation microarrays. *Bioinformatics*
  2014;30(10):1363–9. doi:10.1093/bioinformatics/btu049

## License

MIT — see [LICENSE](LICENSE).
