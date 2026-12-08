# Making the Galaxy tools depend on the released package

`crossarrayEWAS` is in Bioconductor: version 1.0.0 in release 3.24, DOI
`10.18129/B9.bioc.crossarrayEWAS`. Until now the two modelling tools ran
`bin/04_dmr_ml.R` and `bin/05_blocks_hsmm.R`, which `source()` the numerical
core from `bin/ewasml.R` beside them. A Galaxy instance therefore executed a
copy of the core carried in this repository, with no version attached to it.

This branch points those two tools at the published package instead.

## What changed

| | before | after |
|---|---|---|
| Requirements | `r-base`, `bioconductor-limma`, `r-matrix`, `r-optparse`, `r-jsonlite` pinned here | `bioconductor-crossarrayewas 1.0.0`, plus `r-optparse` and `r-jsonlite` for the entry point |
| Script | `bin/04_dmr_ml.R`, `bin/05_blocks_hsmm.R` | `galaxy/crossarrayewas_stage.R --stage regions|blocks` |
| Entry point | sourced internals | `ewas_regions()` and `ewas_blocks()`, the package's public API |
| Outputs | unchanged | unchanged, same filenames in `out/` |

The dependency pins now come from the package's own `DESCRIPTION` by way of
conda, so the version of limma the tool runs can no longer drift from the
version the package was built against.

## What this is blocked on

**Bioconda has no `bioconductor-crossarrayewas` recipe**, so a Galaxy instance
cannot resolve the requirement today. Two things stand between here and a
working dependency:

1. The recipe does not exist. One is ready in
   `conda/bioconda-recipe/bioconductor-crossarrayewas/`, generated in the
   bioconda layout for Bioconductor packages, with the released tarball's
   sha256 (`f78733a2…`) and the dependency pins of Bioconductor 3.24.
2. Bioconda's Bioconductor packages are still on **3.23**
   (`bioconductor-summarizedexperiment` 1.42.0, `bioconductor-genomicranges`
   1.64.0, and `bioconductor-minfi` is further back on 3.22), while
   crossarrayEWAS 1.0.0 is a 3.24 package. Pins written for 3.24 will not
   solve against the current channel. Bioconda rebuilds its Bioconductor stack
   in bulk after each release, so the recipe is best submitted once that
   migration lands, or submitted now with the maintainers asked to hold it
   until then.

Both were checked against the sources rather than assumed: the recipe path
404s on `bioconda-recipes`, and the versions above were read from the recipes
themselves.

## Until then

`main` still carries the tools that run the repository's own scripts, and they
work. Merge this branch when the recipe is published; nothing else in it
depends on the merge.

A local check is possible without bioconda: build the recipe with
`conda build conda/bioconda-recipe/bioconductor-crossarrayewas` against a
channel that has the 3.24 stack, or install the package from Bioconductor into
a conda environment and run

```
Rscript galaxy/crossarrayewas_stage.R --stage regions \
  --in-dir <stage-03 outputs> --out-dir out --exposure days_on_clozapine \
  --subject Subject_ID --covars smoking_score,cd8t,cd4t,bcell,gran,mono,nk
```

which exercises the same path the tool will take.

## One deliberate removal

The block tool's **"Also report the legacy fixed-width collapse"** option is
gone. It reported what the 500 bp gap / 1500 bp width rule would have produced
on the same probes, which was a comparison aid rather than part of the block
call, and the package's public API does not expose it. The comparison is in
the Applications Note and in `docs/results-GSE237561.md`; the tool no longer
recomputes it.

The open-sea restriction is **kept**, in `galaxy/crossarrayewas_stage.R` rather
than in the package: `ewas_blocks()` clusters whatever probes it is given, so
dropping the probe map would have changed the analysis rather than the
packaging. The wrapper applies the same filter stage 05 applies, which is
open-sea, autosomal, and shared between both arrays.
