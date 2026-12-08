#!/usr/bin/env Rscript
## Galaxy entry point that runs the published crossarrayEWAS package.
##
## The region and block tools used to call bin/04_dmr_ml.R and
## bin/05_blocks_hsmm.R, which source bin/ewasml.R from beside themselves. That
## works in a checkout and is how the pipeline runs, but it means a Galaxy
## instance executes a copy of the core carried in this repository rather than
## the released package. Now that crossarrayEWAS is in Bioconductor, the tools
## declare it as a requirement and this script calls its public API:
## ewas_regions() and ewas_blocks(), which take a SummarizedExperiment and
## return a GRanges.
##
## The outputs are written under the names the tool XML already declares, so
## the tool interface does not change. The pipeline's own stage scripts are
## untouched and remain the route used for the published analysis.
##
##   Rscript crossarrayewas_stage.R --stage regions --in-dir in --out-dir out ...
suppressPackageStartupMessages({
  library(optparse)
  library(crossarrayEWAS)
  library(SummarizedExperiment)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--stage", type = "character", default = "regions",
              help = "regions or blocks"),
  make_option("--in-dir", type = "character"),
  make_option("--out-dir", type = "character"),
  make_option("--exposure", type = "character", default = "days_on_clozapine"),
  make_option("--exposure-scale", type = "double", default = 100),
  make_option("--subject", type = "character", default = "Subject_ID"),
  make_option("--covars", type = "character", default = ""),
  make_option("--max-gap", type = "integer", default = 1000L),
  make_option("--rho-min", type = "double", default = 0.30),
  make_option("--decay-bp", type = "double", default = 1000),
  make_option("--lam-grid", type = "character",
              default = "0.05,0.1,0.25,0.5,1.0,2.0,4.0"),
  make_option("--cv-folds", type = "integer", default = 5L),
  make_option("--min-probes", type = "integer", default = 3L),
  make_option("--min-effect", type = "double", default = 0.05),
  make_option("--n-perm", type = "integer", default = 200L),
  make_option("--n-boot", type = "integer", default = 50L),
  make_option("--perm-iter", type = "integer", default = 800L),
  make_option("--perm-scheme", type = "character", default = "within"),
  make_option("--also-naive-perm", action = "store_true", default = FALSE,
              help = "use the unrestricted permutation null instead of the within-participant one"),
  make_option("--probe-map", type = "character", default = "",
              help = "crossarray_probe_map.csv(.gz): probe, status, Relation_to_UCSC_CpG_Island"),
  make_option("--min-fit-clusters", type = "integer", default = 200L),
  make_option("--length-scale", type = "double", default = 250000),
  make_option("--min-post", type = "double", default = 0.80),
  make_option("--min-clusters", type = "integer", default = 3L),
  make_option("--var-method", type = "character", default = "limma"),
  make_option("--seed", type = "integer", default = 1L)
)), convert_hyphens_to_underscores = TRUE)

stopifnot(opt$stage %in% c("regions", "blocks"))
dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)

## ------------------------------------------------------------------ inputs
## read_f64() is exported by the package, so the matrix is read by the same
## code that wrote it rather than by a reimplementation here.
m <- read_f64(file.path(opt$in_dir, "mval"))
pheno <- read.csv(file.path(opt$in_dir, "pheno_used.csv"),
                  stringsAsFactors = FALSE)
anno <- read.csv(file.path(opt$in_dir, "probe_annotation.csv"),
                 stringsAsFactors = FALSE)

M <- m$mat
rownames(M) <- m$rownames
colnames(M) <- m$colnames
if (!is.null(m$rownames)) {
  anno <- anno[match(m$rownames, anno[[1]]), , drop = FALSE]
  if (anyNA(anno[[1]]))
    stop("probe_annotation.csv does not cover every row of the matrix")
}
if (!is.null(m$colnames) && nrow(pheno) == ncol(M)) {
  key <- names(pheno)[vapply(pheno, function(x)
    all(m$colnames %in% as.character(x)), logical(1))]
  if (length(key))
    pheno <- pheno[match(m$colnames, as.character(pheno[[key[1]]])), ,
                   drop = FALSE]
}

## the exposure is scaled here, as the stage scripts do, so that the effect
## reads per unit of the scaled exposure rather than per day
pheno[[opt$exposure]] <- as.numeric(pheno[[opt$exposure]]) / opt$exposure_scale
cov <- if (nzchar(opt$covars))
  trimws(strsplit(opt$covars, ",")[[1]]) else NULL

## Blocks are called on open-sea probes that both arrays carry, which is what
## the pipeline's stage 05 does. The package clusters whatever probes it is
## given, so the restriction stays here rather than moving into the package;
## dropping it would change the analysis, not just the packaging.
if (opt$stage == "blocks" && nzchar(opt$probe_map)) {
  pm <- read.csv(opt$probe_map, stringsAsFactors = FALSE)
  need <- c("probe", "status", "Relation_to_UCSC_CpG_Island")
  if (!all(need %in% names(pm)))
    stop("probe map needs columns: ", paste(need, collapse = ", "))
  i <- match(anno[[1]], pm$probe)
  isl <- ifelse(is.na(pm$Relation_to_UCSC_CpG_Island[i]), "OpenSea",
                pm$Relation_to_UCSC_CpG_Island[i])
  chr <- as.character(anno[[grep("^chr$", tolower(names(anno)))[1]]])
  sel <- isl == "OpenSea" & chr %in% as.character(1:22) &
    !is.na(pm$status[i]) & pm$status[i] == "shared_450K_EPIC"
  message("open-sea, shared, autosomal probes: ", sum(sel), " of ", nrow(anno))
  if (sum(sel) < 1000)
    stop("too few open-sea probes survived filtering to look for blocks")
  M <- M[sel, , drop = FALSE]
  anno <- anno[sel, , drop = FALSE]
}

names(anno) <- tolower(names(anno))
se <- SummarizedExperiment(
  assays = list(M = M),
  rowData = anno[, intersect(c("chr", "pos"), names(anno)), drop = FALSE],
  colData = pheno)

## ------------------------------------------------------------------- run
if (opt$stage == "regions") {
  gr <- ewas_regions(
    se, exposure = opt$exposure, subject = opt$subject, covars = cov,
    assay = "M", max_gap = opt$max_gap, rho_min = opt$rho_min,
    lambda = as.numeric(strsplit(opt$lam_grid, ",")[[1]]),
    cv_folds = opt$cv_folds, decay_bp = opt$decay_bp,
    min_probes = opt$min_probes, min_effect = opt$min_effect,
    n_perm = opt$n_perm,
    perm_scheme = if (opt$also_naive_perm) "naive" else opt$perm_scheme,
    n_boot = opt$n_boot,
    perm_iter = opt$perm_iter, var_method = opt$var_method, seed = opt$seed,
    verbose = TRUE)
  md <- S4Vectors::metadata(gr)

  write.csv(as.data.frame(gr), file.path(opt$out_dir, "dmr_ml.csv"),
            row.names = FALSE)
  cv <- md$lambda_cv
  write.csv(if (is.null(cv)) data.frame(lambda = md$lambda) else
            as.data.frame(cv),
            file.path(opt$out_dir, "lambda_cv.csv"), row.names = FALSE)
  write.csv(data.frame(max_abs_z = md$null_max_abs_z),
            file.path(opt$out_dir, "permutation_null.csv"), row.names = FALSE)
  jsonlite::write_json(list(
    stage = "regions", package = "crossarrayEWAS",
    package_version = as.character(utils::packageVersion("crossarrayEWAS")),
    entry_point = "ewas_regions", args = opt,
    n_regions = nrow(as.data.frame(gr)), n_clusters = md$n_clusters,
    lambda_selected = md$lambda, perm_scheme = md$perm_scheme,
    fit = md$fit, R = R.version.string),
    file.path(opt$out_dir, "run_config.json"), auto_unbox = TRUE, digits = 8)
} else {
  gr <- ewas_blocks(
    se, exposure = opt$exposure, subject = opt$subject, covars = cov,
    assay = "M", max_gap = opt$max_gap, rho_min = opt$rho_min,
    length_scale = opt$length_scale, min_post = opt$min_post,
    min_clusters = opt$min_clusters, min_fit_clusters = opt$min_fit_clusters,
    var_method = opt$var_method,
    seed = opt$seed, verbose = TRUE)
  md <- S4Vectors::metadata(gr)

  write.csv(as.data.frame(gr), file.path(opt$out_dir, "blocks_hsmm.csv"),
            row.names = FALSE)
  write.csv(as.data.frame(md$clusters),
            file.path(opt$out_dir, "openSea_cluster_effects.csv"),
            row.names = FALSE)
  jsonlite::write_json(c(list(
    stage = "blocks", package = "crossarrayEWAS",
    package_version = as.character(utils::packageVersion("crossarrayEWAS")),
    entry_point = "ewas_blocks", args = opt, fit = md$fit,
    R = R.version.string), md$hsmm),
    file.path(opt$out_dir, "hsmm_params.json"), auto_unbox = TRUE, digits = 8)
}

message("done: ", opt$stage, " via crossarrayEWAS ",
        as.character(utils::packageVersion("crossarrayEWAS")))
