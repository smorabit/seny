#' Re-run the sensitivity and the call without refitting
#'
#' The variance fits are the slow part of [assessAll()]; the sensitivity, the
#' composition flag and the call that follow take seconds. `updateSensitivity()`
#' re-runs those from a stored [assessAll()] result, at a new target effect,
#' `pi1` rule, power, FDR or thresholds, so a sensitivity analysis ("at what
#' effect size would these comparisons be adequate?", "does the call depend on
#' the `pi1` rule?") needs no new fit. Settings not given keep the values of the
#' original run (`attr(res, "settings")`).
#'
#' @param res The result of [assessAll()].
#' @param targetLFC,power,fdr,pi1,alphaFixed Sensitivity settings, as in
#'   [assessAll()]; `NULL` keeps the original run's value (pass
#'   `alphaFixed = NA` to drop a fixed alpha the run used).
#' @param thresholds A list of thresholds to change, merged into the original
#'   run's thresholds.
#' @return An [assessAll()] result with the sensitivity, composition and call
#'   columns recomputed and the settings updated.
#' @examples
#' sce <- readRDS(system.file("extdata", "example_sce.rds", package = "seny"))
#' res <- assessAll(sce, sample = "donor", group = "condition",
#'                  annotations = "cell_type", targetLFC = 1, thetaReps = 0)
#' res2 <- updateSensitivity(res, targetLFC = 2)
#' res2[, c("cluster", "expected_recall", "call")]
#' @export
updateSensitivity <- function(res, targetLFC = NULL, power = NULL, fdr = NULL, pi1 = NULL,
                              alphaFixed = NULL, thresholds = list()) {
    x <- require_attr(res, 'pb')
    layers <- require_attr(res, 'layers')
    settings <- require_attr(res, 'settings')
    keep <- function(new, old) if (is.null(new)) old else new
    targetLFC <- keep(targetLFC, settings$targetLFC)
    power <- keep(power, settings$power)
    fdr <- keep(fdr, settings$fdr)
    pi1 <- keep(pi1, settings$pi1)
    alphaFixed <- keep(alphaFixed, settings$alphaFixed)
    if (length(alphaFixed) == 1 && is.na(alphaFixed)) alphaFixed <- NULL
    th <- utils::modifyList(settings$thresholds, thresholds)

    variance <- list(summary = layers$variance, pergene = pergene_fits(attr(res, 'pergene')))
    sensitivity <- estimateSensitivity(variance, targetLFC = targetLFC, power = power, fdr = fdr,
                                       pi1 = pi1, alphaFixed = alphaFixed, recallTarget = th$sensitivity)
    composition <- assessComposition(x, variance, sensitivity, power = power, fdr = fdr,
                                     reference = settings$compReference, thresholds = th)
    out <- callComparisons(layers$design, layers$pseudobulk, layers$variance, sensitivity, th,
                           composition = composition$summary)
    for (cur in c('pb', 'pergene', 'layers')) attr(out, cur) <- attr(res, cur)
    attr(out, 'composition') <- composition
    attr(out, 'settings') <- utils::modifyList(settings, list(
        targetLFC = targetLFC, power = power, fdr = fdr, pi1 = pi1, thresholds = th))
    attr(out, 'settings')['alphaFixed'] <- list(alphaFixed)
    out
}
