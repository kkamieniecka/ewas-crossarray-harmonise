# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
[semantic versioning](https://semver.org/).

## Matched five-repetition permutation null

- `bin/16_matched_null.py`, `bin/16_run_matched.sh`,
  `bin/17_summarise_matched_null.py`, `results/ml_matched_null/`,
  `docs/ml-matched-permutation-null.md`: every permutation of the four primary
  arms run through all five cross-validation repetitions, so the
  five-repetition mean is tested against a null of the same statistic.
- Matched p: GSE237561 exposure 0.010, duration 0.099 (first repetition 0.020);
  GSE142512 native 0.020, harmonised 0.030 (first repetition 0.050 and 0.119).
- `pkg/patches/crossarrayEWAS_1.0.1.patch`: the corrected region null
  (permuted segments restricted to co-methylation clusters) as a patch release
  of crossarrayEWAS 1.0.0.

## Machine learning on the clozapine cohort

- `bin/14_prepare_clozapine_inputs.py`, `bin/14_ml_clozapine.py`,
  `bin/14_run_all.sh`, `bin/15_summarise_ml_clozapine.py`,
  `results/GSE237561/ml_clozapine/`, `docs/ml-clozapine-GSE237561.md`: the
  stage-12 design on GSE237561. No response labels are deposited, so the targets
  are on- versus pre-clozapine within each person (primary) and days on drug.
  Features are centred within person; cell and smoking changes regressed out
  in-fold (and not, as a comparison); within-person permutation null.
- Exposure: within-person AUC 0.718 (95% CI 0.589-0.833), p = 0.010 against
  100 permutations; unadjusted 0.741; cells and smoking alone 0.600 (p = 0.18).
  Days on clozapine is not predictable (r = 0.175, -0.092 to 0.426).
- Chip batch cannot explain it: 35 of 36 baselines share a chip with the same
  person's on-drug samples.

## Feature extraction and selection made defensible

- `bin/12_prepare_ml_inputs.py`, `bin/12_cell_fractions.R`,
  `bin/12_ml_strengthened.py`, `bin/12_run_all.sh`,
  `bin/13_summarise_ml_strengthened.py`, `results/GSE142512/ml_strengthened/`,
  `docs/ml-strengthened-GSE142512.md`: the stage-11 predictor comparison
  rebuilt so its features can be defended. Probe QC is identical on both panels
  (autosomal CpGs, gap-hunting filter); age, sex and six EpiDISH blood-cell
  fractions are regressed out inside each training fold; probes are ranked per
  participant with a moderated t; co-methylation cluster means are added as a
  feature set; five repeats of nested grouped CV; participant-bootstrap
  intervals; 100-permutation nulls for the primary arms; Kuncheva stability.
- Results: participant AUC 0.675 native (0.555–0.784) and 0.652 harmonised
  (0.529–0.764), both p = 0.040 against 100 permutations; age, sex and cells
  alone 0.552 (p = 0.17). Harmonisation costs +0.023 AUC (−0.019 to +0.069).
  A random half of the native panel reached 0.718, and 9 of the 11 probes
  selected in every fold are EPIC-only: EPIC-only content may carry signal.
  Feature stability is low (Kuncheva 0.23–0.27).
- `fast_null` computes the permutation null with each label-free training set
  processed once; checked identical to the full nested loop.
- Stage 11 is unchanged and reproduces exactly (0.6849 / 0.6642).
- Correction to the external-replication entry below: cross-array agreement is
  now compared with one estimator in both cohorts (0.191 vs 0.425), and
  `fig_external_replication.png` panel a is replaced accordingly.

## External replication on an independent cohort, and whether harmonisation costs a predictor anything

- `bin/10_prepare_external_matrix.py`, `bin/11_ml_panel_comparison.py`,
  `results/GSE142512/`, `docs/external-replication-GSE142512.md`: the pipeline
  run outside the cohort it was built on. GSE142512 (DAISY, type 1 diabetes)
  contributes 395 blood samples from 174 subjects across both arrays, with a
  balanced clinical outcome of 87 cases and 87 controls, on a harmonised panel
  of 325,071 autosomal probes.
- Cross-array effect agreement is positive in both cohorts and stronger in the
  larger one: correlation 0.425 with 82.3% sign concordance here against 0.191
  and 64.7% in GSE237561, both from the stage-04 estimator. (Corrected: an
  earlier entry paired 0.425 with the stage-06 value 0.388, a different
  estimator.) The total-variation
  penalty again has no interior optimum under subject-held-out cross-validation,
  so the grid edge is selected in both datasets.
- What did not replicate is the permutation null. Its 95th percentile of
  max |z| is 50.55 against an observed 16.78, where GSE237561 gave 5.99, so no
  region survives family-wise correction despite four times the participants.
  With a median of two visits per subject the within-subject permutation has few
  distinct rearrangements available; this is a limitation of the scheme on
  sparse-visit designs rather than a property of the cohort.
- Holding 211 EPIC samples from 90 participants fixed and changing only the
  feature set, harmonisation discards 50.2% of probes and costs 0.021 AUC at
  participant level (0.685 native, 0.664 harmonised), smaller than the spread of
  the label-permutation null. Penalised logistic regression beats its null on
  both panels at the floor available from 20 permutations; a random forest beats
  nothing on either. The outcome is type 1 diabetes, not treatment response, so
  this bounds the cost of harmonisation and says nothing about clozapine.
- Stage 01 could not be rerun from IDATs in this environment, so the depositors'
  normalised matrices were used and the harmonised panel taken as the
  platform intersection; `results/GSE142512/*/provenance.json` records this on
  every output.

## External validation on samples measured on both arrays, and the dataset search behind the cohort choice

- `bin/09_crossplatform_validation.py`, `results/GSE154566/`,
  `docs/external-validation-GSE154566.md`: the contrast GSE237561 cannot
  provide. In GSE154566, 233 individuals have the identical age-18 blood sample
  assayed on both the 450K and the EPIC array, on 318,576 shared probes.
  Against unrelated individuals a sample matches itself across the platform
  change 233/233 at every panel size from 1,000 probes upward (AUC 0.998 at
  50,000); every failure is a confusion with a monozygotic co-twin, where
  discrimination stays near chance. EPIC reads 0.0333 beta below 450K on the
  same DNA, 37.5% of probes differ by more than 0.05 beta, and per-probe
  agreement tracks between-individual variability (median r 0.086 below SD 0.02,
  0.857 above SD 0.05).
- The same run calibrates `cross_array_r` from stage 06. Reproducing the
  GSE237561 design — two genetically independent groups of 26 and 12, one per
  platform — the correlation between independently fitted effect vectors is
  0.934 across platforms against 0.985 within one platform for the largest 1% of
  effects, but 0.060 across platforms against 0.040 within one platform for the
  lower 90%. At the effect sizes this pipeline operates on, a low
  `cross_array_r` is sampling noise, not platform incompatibility.
- `bin/08_dataset_search.py`, `results/dataset_search/`,
  `docs/dataset-search.md`: six GEO queries, 333 unique records, 59 human
  methylation series screened, and a recorded eligibility decision for every
  candidate. GSE237561 is the only public dataset meeting all primary criteria;
  GSE142512 was assessed and rejected because none of its 174 subjects is
  assayed on both platforms.
- Known limitation of this validation: the matched samples are age-18 blood from
  a twin cohort, family structure is handled by splitting rather than modelled,
  and the calibration exposure is sex rather than a treatment effect.

## Matrix rebuilt from the IDATs, bumphunter across three gap values, Figure 1 matched to Table 1

- The harmonised matrix was regenerated from the GEO IDATs with the recorded
  stage 01 parameters and verified against the recorded run: row names and
  column names identical and in order, all four `probe_filter.csv` flags
  identical over all 452,567 probes, 0 QC failures, 0 sex mismatches.
  `sha256(mval.f64) = 3845f277e9651ec6a9acdb9fe3ab5dc4acde5d7ce15825d5d41f99c33a620ed9`.
  6 min 47 s, peak 10.3 GB vector memory, under minfi 1.56.0 where the original
  used 1.52.1, with no change to the probe set or any filter decision. The
  matrix itself is not committed; `docs/regenerating-harmonised-matrix.md` says
  how to rebuild it.
- `results/GSE237561/bumphunter_maxgap_sweep.csv` and the three
  `bumphunter_regions_maxgap*.csv`: bumphunter rerun on the rebuilt matrix at
  `--max-gap` 300, 500 and 1000 with every other setting as recorded. maxGap
  300 reproduces the published row of `method_comparison.csv` exactly — 214
  regions, median width 1 bp, median 1 probe, cross-array r 0.3973, sign
  concordance 0.7290. At 500 and 1000: 337 and 532 regions, median width 1 bp
  and median 1 probe at both. No region reached family-wise significance at any
  value.
- `results/GSE237561/table1_cross_array_ci.csv`: 95% intervals for cross-array
  correlation (Fisher z) and for the proportion agreeing in direction (Wilson)
  for the four Table 1 rows, with the counts they are computed from. The
  bumphunter maxGap 300 interval for the correlation includes zero, on 27
  regions.
- Figure 1 panels C and D rebuilt to show the matched comparison: panel C is
  region count by method and setting, split into 1-probe, 2-probe and
  3-or-more-probe regions with the total above each bar; panel D is cross-array
  agreement restricted to regions of three or more probes, bumphunter at maxGap
  1000 against co-methylation segmentation, on the shared within-subject
  estimator. Panels A and B are unchanged apart from the method name. The
  legend and alt text in `docs/figure1-legend.md` are rewritten to match, and
  state that co-methylation segmentation has a minimum region size of three
  probes.
- The method is named "co-methylation segmentation" in the figure, its legend,
  the sweep table and `docs/rebuild-and-maxgap.md`. Older documents and the
  pipeline sources still carry the earlier wording.

## Cross-language equivalence, and Figure 1 revised

- `docs/equivalence-4000-probes.md`, `tests/equivalence_4000_table.csv` and
  `tests/equivalence_4000_run.txt`: `bin/ewasml.R` against `bin/ewasml.py` on
  the seeded fixture `tests/gen_equivalence_fixtures.py` writes (4,000 probes,
  39 samples, 12 subjects, seed 20240607). Fifty-five checks, none failed.
  Largest absolute differences: probe-level effects 2.22e-16, standard errors
  8.73e-16, region-level statistics 1.885e-14; cluster assignments and segment
  boundaries agree exactly (0 mismatches over 181 clusters and 169 segments).
  The fixture is pseudo-random rather than methylation data, so this bounds the
  port and not the estimator.
- Figure 1 revised: panel D statistics moved above each scatter so no text sits
  over points, panels C and D given the same height and baseline, panel B's
  sub-10 bp gaps pooled into one wide bin, and the segmentation minimum region
  size (`--min-probes 3`, with `--min-effect 0.05` as recorded in
  `results/GSE237561/run_config.json`) added to the panel C key.
- `docs/regenerating-harmonised-matrix.md`: what a rebuild of `harmonised.rds`
  from the IDATs needs, with every recorded stage 01 parameter and the measured
  timings — 5 min 34 s for stage 01 on 126 arrays, peak vector memory 10.4 GB.
  It also records that the run normalised with `preprocessNoob` per array type
  and `--bmiq FALSE`, which any text describing quantile normalisation
  contradicts.

## Manuscript figures and the probe-spacing baseline

- `figures/01_probe_sets.R` and `figures/02_figure1.py` build Figure 1 of the
  applications note from the recorded run: the workflow, the probe-spacing
  distributions of both native designs against the analysed panel, probes per
  called region, and cross-array agreement under a shared estimator. Both read
  result tables only and rerun no stage.
- `results/GSE237561/spacing_baseline.csv`: probe count, median gap, IQR,
  fraction of gaps above the 300 bp clustering threshold, cluster count and
  single-probe fraction, for native 450K (456,741 probes, median 307 bp), native
  EPIC (816,578, 514 bp), the shared manifest (425,939, 342 bp) and the analysed
  panel (422,898, 343 bp). All four carry the same two filters: autosomes, and
  loci dropped by `dropLociWithSnps(snps = c("SBE", "CpG"), maf = 0.01)`.
- `docs/figure1-report.md` records three things the run's own logs establish and
  the draft had wrong. The published median gap of 335 bp is measured on the
  shared manifest **before** SNP filtering (443,483 probes), while the 220,883
  clusters it is quoted beside come from the filtered 422,898-probe panel, whose
  median gap is 343 bp. The "median width 1 bp" attributed to the blockFinder
  path describes its 202,407 collapsed units, not the four called blocks (median
  2,460.75 bp). And cross-reactive filtering was never active in the recorded
  run, because `bin/01_harmonise.R` applies that list only when
  `EWAS_CROSSREACTIVE` names a file.
- Cross-array agreement in Figure 1D is computed as `bin/06_compare.py` does,
  by re-estimating each region's per-array effect from the same within-subject
  per-probe fits: r = 0.397 with 72.9% sign concordance over 214 bumphunter
  regions, r = 0.388 with 82.1% over 207 segmentation regions. The `effect_450K`
  and `effect_EPIC` columns stored in the region tables are each method's own
  per-array refit and are not comparable between methods.

## Stage 07 — group definition and what the panel cannot call

- `bin/07_pgx_genotypes.R` now states in code which partition the interpretation
  is computed on. `--group-definition` selects `gap` (the partition the detector
  returns) or `class` (the `--het-lo` / `--het-hi` beta thresholds, kept only for
  comparison with earlier runs), `--chip-col`, `--n-perm` and `--seed` control
  the group-by-chip permutation test, and both partitions are written out. The
  interpretation table gained the confounding, invariance and allele-frequency
  columns.
- `results/GSE237561/star_allele_probe_coverage.csv` and
  `identity_probe_positions.csv` replace an argument with a measurement: of 32
  defining variants for the commonly reported alleles of the seven
  CPIC-actionable CYP genes, none coincides with the interrogated CpG of any
  shared probe, the median distance to the nearest shared probe is 3,118 bp, and
  18 of the 32 have no shared probe within 1 kb. All 59 shared identity probes
  were placed from dbSNP; none lies in any of the seven gene windows.
- `tests/validate_audit.py` simulates the audit's detection criteria on the
  cohort's own design, and `results/GSE237561/audit_validation_simulation.csv`
  carries the result: the criteria accept a true variant in 5 to 9% of
  replicates under the observed chip layout and in 95 to 99% when subjects are
  spread across chips, so the null at the five CYP probes is a limit of the
  design rather than a failure of the procedure.

## Stage 07 — pharmacogenomic genotyping from array probes

- `bin/07_pgx_genotypes.R`: calls the Infinium rs identity probes and screens
  CYP-annotated probes for SNP-driven (gapped) beta distributions with
  `gaphunter`, cross-checked against the manifest's documented `Probe_rs` /
  `SBE_rs` / `CpG_rs` variants. The header states the limit the stage cannot
  pass: no CYP star allele and no CYP2D6 structural variation is on either
  array, so no diplotype or metaboliser phenotype is derivable from these data.
- GSE237561 results in `docs/pgx-GSE237561.md`: within-subject rs-probe
  concordance median 1.000 against a between-subject median of 0.373, no sample
  swaps; no subject is present on both arrays, so no within-subject pair crosses
  the array boundary. Of 668 CYP probes, 5 are gapped, all with two clusters and
  only one with a documented variant that does not account for its split; the
  clinically actionable pharmacogenes carry none.
- `tools/fetch_idats.py` rewritten to pull per-sample supplementary files using
  the URLs already in the sample sheet and to verify each as a complete gzip
  stream, because a truncated IDAT only surfaces much later as an obscure
  reader error.
- `docs/results-GSE237561.md`: the probe-map note corrected — the original file
  was recovered rather than lost, its shared-probe count is the one the
  concordance table records, and it supersedes the rebuild.

## [Unreleased]

### Changed
- **`stability_selection()` no longer takes a `seed`** and no longer calls
  `set.seed()`. A library function must not reset its caller's random number
  stream; BiocCheck flags it and is right to. The function now draws from the
  caller's stream, `bin/04_dmr_ml.R` calls `set.seed(opt$seed + 7L)`
  immediately before it — the same sequence the argument produced, so stage-04
  output is unchanged — and the vignette and the cross-language equivalence
  test seed at their call sites. `bin/ewasml.py` keeps its `seed`, because
  `np.random.default_rng()` is local to the call and touches no global state;
  the divergence is commented in both cores. A new generated test asserts the
  caller's stream is where it was left. BiocCheck is now at 1 error, 0
  warnings, 5 notes, with `R CMD check` Status OK.

### Added
- Author metadata: `DESCRIPTION`, `CITATION.cff` and the vignette now name
  all three authors in the manuscript's order, each with a Bradford address
  and an ORCID — Katarzyna Kamieniecka (0009-0004-2454-5950, `aut`/`cre`),
  Samantha McLean (0000-0001-9328-8928, `aut`) and Krzysztof Poterlowicz
  (0000-0001-6173-5674, `aut`) — with the Bradford affiliation in
  `CITATION.cff`. No `fnd` role: the work is PhD research, not
  grant-supported. This closes the BiocCheck ORCID note, taking it to 5
  notes. `Authors@R` is written by `tools/build_pkg.py`.
- `pkg/R-src/classes.R`: class entry points, the piece Bioconductor reviewers
  ask for by name. `fit_within_se()` fits from a `SummarizedExperiment` (or a
  `GenomicRatioSet`, which extends one), resolving exposure, subject and
  covariates from `colData` by name or by vector, expanding named covariates
  with `model.matrix()`, refusing covariates with missing values rather than
  silently shortening the design, reporting which level of a two-level
  exposure is coded high, and warning when the assay looks like beta values.
  `probe_coords()` reads coordinates from `rowRanges()` or `rowData()`,
  `sort_probes()` applies genomic order once — never silently, because the
  region and block callers read adjacent rows as adjacent probes — and
  `as_granges()` converts region or block tables to `GRanges`, keeping
  `max_abs_z` in `metadata()`. The layer is the only part of the package not
  generated from `bin/ewasml.R`: the core stays base R plus limma so the stage
  drivers can source it without a Bioconductor stack, so
  `SummarizedExperiment`, `GenomicRanges`, `S4Vectors` and `IRanges` are
  `Suggests` behind `requireNamespace()` guards — which also rules out S4
  methods, since `setMethod()` needs the generic's package at install time.
  `tools/build_pkg.py` copies `pkg/R-src/` and `pkg/tests-src/` into the
  generated tree and folds their `@export` tags into the generated
  `NAMESPACE`; `tests/test_pkg_identity.R` excludes the copied files from the
  body comparison but asserts they are in the tree, so a copy step that
  stopped working cannot pass as unchanged. 37 new `testthat` expectations,
  the load-bearing one being that `fit_within_se()` returns exactly what
  `fit_within()` returns on the same data.
- `pkg/vignettes-src/crossarrayEWAS.Rmd`: the package vignette, which
  Bioconductor will not review a package without. It simulates a two-array
  longitudinal cohort — array generation nested in subject, exposure varying
  within subject, probes in co-methylated clusters, one short region and one
  long shallow block planted — and walks the whole estimator chain over it,
  recovering the planted region effect (0.303 against 0.30) and the planted
  block (618 kb over 51 clusters, posterior 0.998). No study data is
  committed. Six paragraphs are marked `[AUTHOR: ...]` where the text is a
  claim about the cohort or about reporting practice rather than about the
  code. Edited in `pkg/vignettes-src/`; `tools/build_pkg.py` copies it into
  the generated tree, which `DESCRIPTION` now declares with
  `VignetteBuilder: knitr`.
- `tools/sync-to-pkg-repo.sh` publishes the generated package tree to a
  standalone `crossarrayEWAS` repository, which is what a Bioconductor
  submission requires: precheck matches the `Package` field against the
  repository name, case sensitive, with the package at the root. Takes a
  checkout and a remote name, so the same script serves the submitter's
  repository before the issue and the R-universe staging remote after it.
  Regenerates and runs the identity test first, mirrors with `--delete`, and
  commits nothing.
- `pkg/pkg-repo-template/.github/workflows/r-universe.yml`: the R-universe
  workflow that reproduces the submission build (`universe: bioc`,
  `organization: bioconductor`, which is what enables BiocCheck) on four
  platforms. The sync script installs it into the package repository when it
  is absent, so the report can be had before the submission issue is opened
  rather than after — once the issue is open, a new report costs a z-level
  version bump.
- `pkg/crossarrayEWAS` (version 0.99.0): the numerical core as an installable
  R package, so the Galaxy wrappers and the Nextflow stages can require a
  version rather than vendoring `bin/ewasml.R`. Generated by
  `tools/build_pkg.py`, which copies function bodies verbatim and rewrites
  only the comment above each one into roxygen; 18 exported functions with
  manual pages, 4 internals, and 142 `testthat` expectations covering the
  properties the estimators promise (shrinkage towards the prior, subject
  intercepts absorbed exactly, fold assignment order-invariant, the
  denoiser's data and constant limits, region effects as precision-weighted
  means, block posteriors summing to one, subject-preserving permutation).
  `R CMD check` is clean; `BiocCheck` reports the gaps, which are itemised
  with their resolutions in `docs/bioconductor-gaps.md`.
- `tests/test_pkg_identity.R` compares every function in the generated package
  against `bin/ewasml.R` definition by definition, and runs in CI, so a hand
  edit to the package copy cannot silently fork the core.
- `conf/conda-recipe/r-crossarrayewas/` builds the package as a conda package,
  `noarch: generic` since it is pure R. Named `r-*` rather than
  `bioconductor-*` because bioconda reserves that prefix for packages in a
  Bioconductor release and generates those recipes from the release manifest.
- `pkg/crossarrayEWAS` now exports `pinv()`, and carries property tests for
  it and for the two within-transform helpers (`test-linalg.R`): the
  pseudo-inverse identity on a singular within-transformed cross-product,
  agreement with `solve()` when well conditioned, the `rcond` cutoff, both
  demean directions as exact projections, and the two as transposes of each
  other.
- Two behaviours of the core are now documented because the package's tests
  pinned them down: `moderate_variance()` returns its input unchanged when
  fewer than 100 variances are finite and positive (the prior cannot be
  fitted), and `call_blocks()` reports `width` inclusively as
  `end - start + 1`.

### Changed
- `bin/ewasml.R`: `cand[st:min(...)]` is now `cand[seq.int(st, min(...))]` and
  the four `1:3` occurrences in the transition-matrix construction are
  `seq_len(3)`. The first clears a BiocCheck **error** — the linter reads
  `st:min(` as a `pkg:foo()` namespace access — and the rest clear its `1:n`
  note. R syntax only, identical semantics for `chunk >= 1L`, so
  `bin/ewasml.py` needed no mirror; the identity test and all 142 package
  tests pass unchanged. BiocCheck is now at 1 error (the maintainer's
  support-site registration, which no build can supply), 1 warning and 6
  notes.
- `tools/run_checks.sh` builds and checks the vignette instead of passing
  `--no-build-vignettes`, now that there is one. Two latent bugs in it
  surfaced doing so: it assumed the `Suggests` were installable locally, when
  `SummarizedExperiment` and `GenomicRanges` have no osx-arm64 bioconda build
  (it now sets `_R_CHECK_FORCE_SUGGESTS_=false`, as the submission machines
  have them), and it hardcoded a repository-relative `R_LIBS_USER` although
  the development library is scratch that lives outside the repository —
  which is why BiocCheck reported itself as not installed. It now honours an
  existing `R_LIBS_USER`.
- `bin/04_dmr_ml.R` and `bin/05_blocks_hsmm.R` load the `crossarrayEWAS`
  package when it is installed and fall back to sourcing `bin/ewasml.R` when
  it is not, recording which route ran as `core_source` in the stage's run
  record. On the stage-05 fixture the two are interchangeable: the output CSVs
  are byte-identical and all 17 compared `hsmm_params.json` fields agree.
- `galaxy/macros.xml`: `requirements_r_ml` (stages 04 and 05) moves from R 4.4
  with limma 3.62.0 to R 4.5 with limma 3.66.0, and its Matrix, optparse and
  jsonlite pins move with it. That is the floor `crossarrayEWAS` declares, and
  the only one of the three tools' requirement sets that resolves on Apple
  silicon — verified by solving and installing it. `ewas_harmonise` is left
  alone: `bioconductor-minfi` requires `bioconductor-illuminaio`, which has no
  osx-arm64 build at any version, so that tool stays x86-only.

### Fixed
- The Galaxy tool tests could not run at all: `galaxy/ewas_dmr_ml.xml` and
  `galaxy/ewas_blocks_hsmm.xml` referenced five `test-data` files that were
  never committed, so `planemo test` failed at collection. The fixtures are
  now in `galaxy/test-data/`, generated from
  `tests/gen_equivalence_fixtures.py` (4000 synthetic probes, 39 arrays, 12
  subjects — no study data).
- `05_blocks_hsmm.R` refused to fit below a hard-coded 200 open-sea clusters,
  a floor no option could reach and one that no small panel can clear, which
  made the block tool untestable. The floor is now `--min-fit-clusters`
  (default `200`, so production behaviour is unchanged) and is exposed in the
  wrapper; the tool test sets `100`. Its error message also advised relaxing
  `--rho-min`/`--max-gap`, which merges probes and yields *fewer* clusters —
  it now names the direction that actually splits them and reports both counts.
- `ewas_blocks_hsmm.xml` published the open-sea cluster table as `format="csv"`
  while handing Galaxy the gzipped file, so the job failed while setting
  metadata (`UnicodeDecodeError` on the gzip magic byte) and no output was
  collected. The wrapper now decompresses that table before Galaxy picks it
  up; the Nextflow stage still writes it gzipped. Found by `planemo test`, and
  invisible to the serverless runner, which does not check datatypes.
- `-profile test` skipped the comparison stage entirely: `COMPARE` was inside
  the `if (params.run_baseline)` branch, so the smoke test stopped one stage
  short of the table it exists to produce. `COMPARE` now always runs and is
  handed an empty baseline channel when the legacy stage is off;
  `06_compare.py --baseline-dir` became optional and reports the replacement
  methods only in that case, with the row set and the common-footing loop
  driven off one spec list so they cannot fall out of step.
- `COMPARE` was never given the per-probe model directory, so the pipeline as
  wired could not produce the `*_common` columns — the only cross-array
  numbers that are comparable between methods. `PROBE_MODEL.out` is now an
  input and `--probe-model-dir` is passed.
- Published outputs landed one directory too deep
  (`results/dmr/dmr/dmr_ml.csv`): every process already emits its stage
  directory, and `publishDir` appended it again. Publishing is now flat to
  `params.outdir` across all eight processes.
- `workflow.onComplete` in `nextflow.config` called `log.info`, which is not
  bound in that scope; the resulting handler error masked the real failure on
  every failed run. It prints instead.
- The `test` profile inherited the 32 GB `r_heavy` memory request, which the
  local executor refuses outright on a smaller machine, so the run failed
  before submitting any work. The profile now sets its own resource requests.
- `06_compare.py` falls back to a plain pipe table when pandas' optional
  `tabulate` dependency is absent, instead of failing at the last stage.

### Added
- The `galaxy/` wrappers are now also published as a standalone,
  Tool Shed-installable suite at
  [bioinfbrad/ewas-crossarray-harmonise](https://github.com/bioinfbrad/ewas-crossarray-harmonise),
  extracted at commit `e4c54cf`. That repository vendors the drivers from
  `bin/` into its own `scripts/` and is refreshed from a checkout of this one;
  the wrappers continue to be developed here.
- `planemo lint` and `planemo test` run in CI (`galaxy-tool-tests` job) on the
  two wrappers that carry `<tests>`, with dependency resolution off against a
  micromamba environment holding the R requirements, and the planemo report
  uploaded as a build artifact. Linting fails on errors only, so the
  `TestsMissing` warning on `ewas_harmonise` (it needs IDATs) stays visible
  without failing the build.
- `tests/run_galaxy_tool_tests.py`: runs a tool's `<tests>` without a Galaxy
  server, for sandboxes where planemo cannot bind a local port. It renders the
  `<command>` with Cheetah from the test values plus the XML defaults, executes
  it, and checks `expect_num_outputs` and `<assert_contents>`. It does not
  replace planemo — no datatype, metadata, output-format or dependency-
  resolution checks.
- `bin/05_blocks_hsmm.R` and the block model in `bin/ewasml.R`
  (`dist_transitions`, `fit_block_hsmm`, `call_blocks`, `state_labels`): the
  §2.7 block finder ported to R, now the pipeline default (`--blocks_impl r`).
  The Python implementation stays in the tree (`--blocks_impl python`). The
  HSMM draws no random numbers, so the two agree exactly, not in distribution:
  identical clusters, blocks and directions, posteriors to 5e-16.
- `tests/test_stage05_equivalence.py` and `--stage-dir` in
  `tests/gen_equivalence_fixtures.py`: a stage-level check that runs both
  stage-05 drivers end to end and compares every output file, including the
  case where an array arm is unidentified. Both defects below were in driver
  code, out of reach of the function-level fixtures.
- `state_labels()` in both cores, plus `state_labels` and `implementation` in
  `hsmm_params.json`, so the two records compare field for field.
- `bin/ewasml.R` and `bin/04_dmr_ml.R`: the §2.6 region finder ported to R,
  now the pipeline default (`--dmr_impl r`). The Python implementation stays
  in the tree and is selectable with `--dmr_impl python`.
- `tests/test_equivalence.R` + `tests/gen_equivalence_fixtures.py`: the R core
  must reproduce the Python core on generated inputs — effects and region
  statistics to 1e-15, cluster ids, breakpoints and region boundaries exactly.
  Run in CI without limma, whose comparison then skips.
- `within_df()` in both cores: residual degrees of freedom of the
  within-subject fit, `n_samples - n_subjects - rank(within design)`.
- `fold_assign()` in both cores: cross-validation folds assigned by a hash of
  `(seed, subject id)` instead of an RNG shuffle, so the selected smoothness
  is identical across languages and library versions.
- `p_fwer_within_mcse` (and `p_fwer_naive_mcse`) in `dmr_ml.csv`: Monte Carlo
  standard error of each permutation p-value, with a log line counting regions
  within two standard errors of 0.05.
- `--var-method limma|mom` (R only) on both R stages, and `--cv_folds` as a
  Nextflow parameter. Stage 05 initially shipped without the flag, which made
  it silently require limma; the stage-level check runs `mom` on both sides,
  which is the comparison that isolates the port and keeps CI limma-free.

### Fixed
- Block direction was labelled by assuming the zero-effect HSMM state is the
  middle of the three. When all cluster effects fall on one side of zero the
  state pinned at mu = 0 sorts to an end, and the middle state is then a
  genuine effect state reported as "no change". On a fixture forcing that
  ordering the fix takes the call from 10 blocks to 22. Both implementations
  now label relative to the identified neutral state and log which single
  direction remains callable when it sorts to an end. `blocks_hsmm.csv` and
  `openSea_cluster_effects.csv.gz` produced before this fix understate the
  block count; see `docs/results-GSE237561.md`.
- `hsmm_params.json` was not always valid JSON: a declined array arm or an
  empty legacy fixed-width selection put a bare `NaN` (Python) or the string
  `"NA"` (R) in the file, so no strict parser could read it and the two
  implementations disagreed on how an absent value is spelled. Both now
  serialise every non-finite value as `null`.
- Stage 05's per-array check tested subject count alone before fitting an arm;
  it now requires residual degrees of freedom after the within transform, the
  same guard stage 04 uses, and declines the arm with a log line instead of
  returning numbers from an unidentified fit.
- Cross-validation, stability selection and per-array replication skipped
  subsets by subject count alone; a fold of mostly single-visit subjects has
  no within-subject information and crashed the stage. All three now test
  identification with `within_df` and skip with a counted log line; the stage
  errors only when no fold is estimable.
- The Galaxy region-finder wrapper ran the Python script with the Python
  requirement set; it now runs R with `requirements_r_ml` (r-base, limma,
  Matrix, optparse, jsonlite — neither minfi nor bumphunter).

## [Unreleased]

### Fixed

- `nextflow.config` parses under the strict config parser introduced in
  Nextflow 25. Three problems, all of which only appeared once the workflow was
  run through Nextflow itself rather than stage by stage: a `def` timestamp
  declaration (rejected — "variable declarations cannot be mixed with config
  statements", the nf-core idiom that worked under 23/24), quoted resource
  literals such as `'8.GB'` (a quoted value is parsed as a memory or duration
  string, where the valid forms are `'8 GB'` and `'8 h'`; the dotted form is
  only valid unquoted), and a top-level `workflow.onComplete { }` in `main.nf`
  (now a config closure, which still reports on a failed run).
- `params.outdir` is declared in `nextflow.config`, which references it for the
  timeline, report, trace and DAG paths. It was declared only in `main.nf`, and
  because the config is evaluated before the script, the audit trail was written
  under `null/pipeline_info/` unless `--outdir` was given explicitly.

### Changed

- CI checks workflow syntax with `nextflow lint` rather than
  `nextflow run . --help`, which executed the workflow and failed on the
  required `--sheet` guard instead of testing syntax. Profile and lint failures
  are emitted as `::error::` annotations so the message is visible in the run
  summary without opening the log.

## [0.1.0] - 2026-09-05

First working version. Validated end to end on GSE237561 (126 arrays,
38 subjects, two cohorts across 450K and EPIC); see
[`docs/results-GSE237561.md`](docs/results-GSE237561.md).

### Added

- `01_harmonise.R` — per-array QC in native probe space, then merge through
  `minfi::combineArrays()`. Exports a raw `float64` M-value matrix so the
  numerical stages need no R dependency, and optionally a `GenomicRatioSet`
  so the legacy baseline runs on the identical matrix.
- `02_probe_model.R` — repeated-measures probe-level model with a subject
  term, variance moderation, and per-array fits for cross-array checks.
- `03_baseline_bumphunter.R` — the legacy minfi §2.6/§2.7 path, run on the
  same harmonised matrix as the replacements so the comparison is controlled.
- `04_dmr_ml.py` — §2.6 replacement: co-methylation clustering, weighted
  total-variation segmentation, held-out-subject cross-validation,
  within-subject permutation, stability selection, cross-array generalisation.
- `05_blocks_hsmm.py` — §2.7 replacement: distance-aware 3-state HMM over
  open-sea co-methylation clusters with soft boundaries and per-block
  posteriors.
- `06_compare.py` — controlled old-vs-new benchmark. Re-estimates every
  method's per-array region effect from a single shared within-subject
  estimator, so the cross-array comparison reflects unit selection rather
  than estimator choice.
- `ewasml.py` — numerical core, with 17 property-based tests in
  `tests/test_ewasml.py`.
- Nextflow DSL2 workflow with `conda`, `docker`, `singularity` and `test`
  profiles.
- Galaxy wrappers for the harmonisation, region and block tools, sharing a
  `macros.xml` that defines the longitudinal design inputs once.

### Known limitations

- Cross-validation over the smoothness parameter finds no interior optimum on
  the GSE237561 panel; the region set is invariant across the whole range
  tested, so this does not affect the result. See §7 of the results document.
- The cross-reactive probe list is not yet applied (the filter column is
  present and always `FALSE`).
- No Galaxy wrapper for `02_probe_model.R` yet; it runs as a standalone
  `Rscript` stage inside Nextflow.
- Galaxy tool tests have no committed fixtures — see `tests/test-data/`.
