#' Assess every pseudobulk comparison end to end
#'
#' The main entry point. Runs the pipeline on a single-cell dataset:
#' [pbSetup()] -> [assessDesign()] -> [assessPseudobulk()] ->
#' [estimateVariance()] -> [estimateSensitivity()] -> [assessComposition()] ->
#' [callComparisons()], and
#' returns the comparison table with an Adequate / Underpowered / Caution /
#' Invalid call per cluster-by-contrast comparison.
#'
#' @inheritParams pbSetup
#' @param method DE method whose variance model the call should match, passed to
#'   [estimateVariance()]: `"edgeR"`, `"deseq2"` or `"voom"`. `"edgeR"`/`"deseq2"`
#'   require `aggregation = "sum"`; `aggregation = "mean"` requires `"voom"`.
#' @param targetLFC Primary target absolute log2 fold-change driving the call.
#' @param power,fdr,pi1,alphaFixed Sensitivity settings passed to
#'   [estimateSensitivity()].
#' @param thresholds A list from [defaultThresholds()].
#' @param compReference Source of the per-cell subtype expression in
#'   [assessComposition()]: `"reference"` (default) or `"pooled"`.
#' @param thetaReps Subsample repeats for the cell-level theta fit, passed to
#'   [pbSetup()]; `0` skips it (the call is unchanged, the variance
#'   decomposition is `NA`).
#' @return A [S4Vectors::DataFrame], one row per comparison, with the metrics,
#'   the `call`, a `reason` and `flags`. An error in one comparison makes it
#'   Invalid with the message in its reason; it does not stop the run. The
#'   [pbSetup()] object is attached as `attr(, "pb")`, the per-gene table
#'   (standard errors, p-values and log2 fold changes, enough for
#'   [updateSensitivity()] to re-run the call without refitting) as
#'   `attr(, "pergene")`, the design, pseudobulk and variance tables as
#'   `attr(, "layers")`, the full
#'   [assessComposition()] result as `attr(, "composition")` and the settings
#'   of the run (method, target, thresholds, seny version) as
#'   `attr(, "settings")`, which [reportSeny()] reads. Composition beyond
#'   the cluster share needs two nested annotation levels in `annotations`
#'   (e.g. broad and fine).
#' @examples
#' sce <- readRDS(system.file("extdata", "example_sce.rds", package = "seny"))
#' res <- assessAll(sce, sample = "donor", group = "condition",
#'                  annotations = "cell_type", targetLFC = 1, thetaReps = 0)
#' table(res$call)
#' res[, c("cluster", "call", "reason")]
#' @export
assessAll <- function(sce, sample, group, annotations, covariates = character(0),
                      screen = character(0), contrasts = NULL, minCells = 10, aggregation = c('sum', 'mean'),
                      assayName = 'counts', method = c('edgeR', 'deseq2', 'voom'),
                      targetLFC = 1, power = 0.8, fdr = 0.05,
                      pi1 = 'discoveries', alphaFixed = NULL, thresholds = defaultThresholds(), thetaReps = 0,
                      compReference = c('reference', 'pooled'),
                      BPPARAM = BiocParallel::SerialParam()) {
    method <- match.arg(method)
    x <- pbSetup(sce, sample = sample, group = group, annotations = annotations,
                 covariates = covariates, screen = screen, contrasts = contrasts, minCells = minCells,
                 aggregation = aggregation, assayName = assayName, thetaReps = thetaReps,
                 BPPARAM = BPPARAM)
    design <- assessDesign(x)
    pseudobulk <- assessPseudobulk(x)
    variance <- estimateVariance(x, method = method, BPPARAM = BPPARAM)
    th <- utils::modifyList(defaultThresholds(), thresholds)
    sensitivity <- estimateSensitivity(variance, targetLFC = targetLFC, power = power,
                                       fdr = fdr, pi1 = pi1, alphaFixed = alphaFixed,
                                       recallTarget = th$sensitivity)
    composition <- assessComposition(x, variance, sensitivity, power = power, fdr = fdr,
                                     reference = match.arg(compReference), thresholds = th)
    res <- callComparisons(design, pseudobulk, variance$summary, sensitivity, th,
                           composition = composition$summary)
    attr(res, 'pb') <- x
    attr(res, 'composition') <- composition
    attr(res, 'pergene') <- collect_pergene(variance$pergene)
    attr(res, 'layers') <- list(design = design, pseudobulk = pseudobulk, variance = variance$summary)
    attr(res, 'settings') <- list(
        annotations = annotations, sample = sample, group = group, covariates = covariates, screen = screen,
        method = method, aggregation = match.arg(aggregation), targetLFC = targetLFC, power = power,
        fdr = fdr, pi1 = pi1, alphaFixed = alphaFixed, minCells = minCells, thetaReps = thetaReps,
        compReference = match.arg(compReference),
        thresholds = th,
        version = tryCatch(as.character(utils::packageVersion('seny')), error = function(e) NA_character_))
    res
}

#' Flatten the per-comparison fits into one per-gene table, for the plots and
#' for re-running the sensitivity without refitting ([updateSensitivity()])
#' @noRd
collect_pergene <- function(pergene) {
    by_gene <- function(v, g) {
        if (is.null(v)) return(rep(NA_real_, length(g)))
        if (is.null(names(v))) return(unname(v))
        unname(v[g])
    }
    rows <- lapply(names(pergene), function(k) {
        f <- pergene[[k]]
        data.frame(comparison = k, gene = f$genes, acpm = f$acpm,
                   se_log2 = f$se_log2, df = f$df, pvalue = by_gene(f$pvalue, f$genes),
                   logfc = by_gene(f$logfc, f$genes), stringsAsFactors = FALSE)
    })
    if (length(rows) == 0) return(NULL)
    do.call(rbind, rows)
}

#' The per-gene table back as the per-comparison fits that
#' [estimateSensitivity()] and [assessComposition()] read
#' @noRd
pergene_fits <- function(pergene) {
    if (is.null(pergene)) return(list())
    lapply(split(pergene, factor(pergene$comparison, levels = unique(pergene$comparison))), function(cur) {
        has_p <- !all(is.na(cur$pvalue))
        list(genes = cur$gene, se_log2 = cur$se_log2, df = cur$df, acpm = cur$acpm,
             pvalue = if (has_p) stats::setNames(cur$pvalue, cur$gene) else NULL,
             logfc = if (has_p) stats::setNames(cur$logfc, cur$gene) else NULL)
    })
}
