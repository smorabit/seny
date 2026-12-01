#' Assemble the comparison table and make the adequacy call
#'
#' Merges the layer metrics into one tidy table, one row per comparison, and
#' assigns each comparison a call: **Invalid** (the contrast is not estimable, or
#' too few samples per group), **Caution** (estimable but the condition is
#' confounded with a covariate, cell-count imbalance tracks the condition under
#' DESeq2 (whose FDR control it breaks; with edgeR or voom the imbalance is
#' reported in the reason but does not change the call), or a
#' subtype shift within the cluster would by itself make enough genes look DE;
#' see [assessComposition()]),
#' **Underpowered** (valid but the expected recall at the target effect is below
#' `thresholds$sensitivity`, or too few testable genes), or **Adequate**. Severity order is
#' Invalid > Caution > Underpowered > Adequate; the `reason` column lists every
#' flag so the single call never hides a second problem.
#'
#' @param design,pseudobulk,variance,sensitivity The outputs of [assessDesign()],
#'   [assessPseudobulk()], [estimateVariance()] (its `$summary`) and
#'   [estimateSensitivity()].
#' @param composition Optional `$summary` of [assessComposition()]. `NULL`
#'   (default) skips the composition columns and flag.
#' @param thresholds A list from [defaultThresholds()].
#' A comparison whose design is not estimable, or with fewer than
#' `thresholds$minSamples` samples in a group, has no power metrics (they are
#' `NA` and its reason does not call it underpowered). An error raised by any
#' layer for one comparison (kept in the layer table's `attr(, "errors")`)
#' makes that comparison Invalid, with the message in its reason and in the
#' `error` column.
#'
#' Some notes are informational and never change the call: covariates left out
#' of a comparison's design because they are constant there, a significant
#' subtype shift too small for the composition flag at this power, and a
#' cluster with exactly the cells of a coarser one (`same_cells_as`).
#'
#' @return A [S4Vectors::DataFrame], one row per comparison, with all metrics,
#'   the `call`, a `reason` string, `flags`, the same flags as short codes
#'   separated by `;` (`error`, `confounded`, `imbalance`, `composition`,
#'   `few_testable`, `underpowered`, `too_few_samples`, `not_estimable`, and
#'   the informational `covariate_dropped`, `subtype_shift` and `same_cells`;
#'   empty when adequate), and `error`.
#' @examples
#' sce <- readRDS(system.file("extdata", "example_sce.rds", package = "seny"))
#' x <- pbSetup(sce, sample = "donor", group = "condition",
#'              annotations = "cell_type", thetaReps = 0)
#' variance <- estimateVariance(x)
#' sens <- estimateSensitivity(variance, targetLFC = 1)
#' res <- callComparisons(assessDesign(x), assessPseudobulk(x), variance$summary, sens)
#' res[, c("comparison", "call", "reason")]
#' @export
#' @importFrom S4Vectors DataFrame
callComparisons <- function(design, pseudobulk, variance, sensitivity,
                            thresholds = defaultThresholds(), composition = NULL) {
    parts <- list(design = design, pseudobulk = pseudobulk, variance = variance,
                  sensitivity = sensitivity)
    if (!is.null(composition)) parts$composition <- composition
    errors <- layer_errors(parts)
    cov_metrics <- attr(design, 'covariates')
    parts <- lapply(parts, as.data.frame)
    tab <- Reduce(function(a, b) merge(a, b, by = 'comparison', all = TRUE), parts)
    tab$error <- unname(errors[tab$comparison])
    # power means nothing for a design that cannot be estimated or has too few
    # samples to be tested (an Invalid call)
    no_power <- is.na(tab$estimable) | !tab$estimable | is.na(tab$nA) | is.na(tab$nB) |
                pmin(tab$nA, tab$nB) < th_min_samples(thresholds)
    power_cols <- intersect(c('pi1', 'alpha', 'expected_recall', 'lfc_adequate', 'sensitivity_fraction',
                              'median_mde', 'median_mde_fdr', 'median_mde_fixed', 'median_power'),
                            colnames(tab))
    tab[no_power, power_cols] <- NA
    th <- utils::modifyList(defaultThresholds(), thresholds)
    call <- character(nrow(tab)); reason <- character(nrow(tab)); codes <- character(nrow(tab))

    for (i in seq_len(nrow(tab))) {
        r <- tab[i, ]
        flags <- character(0)
        failed <- !is.na(r$error)
        confounded <- (!is.na(r$max_cramerV) && r$max_cramerV >= th$cramerV) ||
                      (!is.na(r$max_vif) && r$max_vif >= th$vif)
        cells_cut <- cells_cond_cutoff(r$nA + r$nB, th$cellsCondCor, th$cellsCondAlpha)
        imbalanced <- !is.na(r$cells_cond_cor) && abs(r$cells_cond_cor) >= cells_cut
        # imbalance breaks DESeq2's FDR control; edgeR and voom stay calibrated
        # (threshold audit on E7), so for them it is reported, not a Caution
        method <- if (is.null(r$method) || is.na(r$method)) NA_character_ else as.character(r$method)
        imbalance_caution <- imbalanced && (is.na(method) || method == 'deseq2')
        few_testable <- !no_power[i] && !is.na(r$n_testable) && r$n_testable < th$minTestable
        underpowered <- !is.na(r$expected_recall) && r$expected_recall < th$sensitivity
        too_few <- is.na(r$estimable) || !r$estimable ||
                   min(r$nA, r$nB) < th$minSamples
        shifted <- !is.null(r$comp_min_fdr) && !is.na(r$comp_min_fdr) && r$comp_min_fdr < th$compFDR
        comp_shift <- shifted && !is.na(r$frac_comp_expected) && r$frac_comp_expected >= th$compFrac
        shift_note <- shifted && !comp_shift
        dropped <- !is.null(r$covariates_dropped) && !is.na(r$covariates_dropped) &&
                   nzchar(r$covariates_dropped)
        same_cells <- !is.null(r$same_cells_as) && !is.na(r$same_cells_as)

        if (failed) flags <- c(flags, paste('error:', r$error))
        if (confounded) flags <- c(flags, confounded_reason(r, cov_metrics, th))
        if (imbalanced) flags <- c(flags, sprintf('cell-count imbalance correlated with condition (r %.2f, cutoff %.2f at %d samples; %s)',
                                                  r$cells_cond_cor, cells_cut, r$nA + r$nB,
                                                  if (imbalance_caution) 'DESeq2 loses FDR control here; consider edgeR or voom'
                                                  else 'reported only: edgeR and voom stay calibrated'))
        if (comp_shift) flags <- c(flags, sprintf('composition shift within the cluster (%s %.0f%% -> %.0f%%, FDR %.2g): ~%.0f genes (%.1f%%) expected to look DE from the shift alone',
                                                  r$comp_child, 100 * r$comp_share_A, 100 * r$comp_share_B,
                                                  r$comp_min_fdr, r$exp_comp_deg,
                                                  100 * r$frac_comp_expected))
        if (shift_note) flags <- c(flags, sprintf('subtype shift within the cluster reported (%s %.0f%% -> %.0f%%, FDR %.2g), not flagged: %s',
                                                  r$comp_child, 100 * r$comp_share_A, 100 * r$comp_share_B,
                                                  r$comp_min_fdr,
                                                  if (is.na(r$frac_comp_expected)) 'its expected DEGs could not be estimated'
                                                  else sprintf('~%.0f genes (%.2f%%) expected to look DE from it at this power',
                                                               r$exp_comp_deg, 100 * r$frac_comp_expected)))
        if (few_testable) flags <- c(flags, sprintf('too few testable genes (%d)', r$n_testable))
        if (underpowered) flags <- c(flags, underpowered_reason(r))
        empty_group <- !is.na(r$nA) && !is.na(r$nB) && min(r$nA, r$nB) == 0
        if (too_few) flags <- c(flags, if (isTRUE(r$estimable)) 'too few samples per group'
                                       else if (empty_group) sprintf('no pseudobulk in one group (%s %d, %s %d)',
                                                                     r$A, r$nA, r$B, r$nB)
                                       else 'design not estimable (rank-deficient or nested)')
        if (dropped) flags <- c(flags, sprintf('%s constant across these pseudobulks, not adjusted for',
                                               r$covariates_dropped))
        if (same_cells) flags <- c(flags, sprintf('same cells as %s', r$same_cells_as))

        codes[i] <- paste(c(if (failed) 'error', if (confounded) 'confounded', if (imbalanced) 'imbalance',
                            if (comp_shift) 'composition', if (few_testable) 'few_testable',
                            if (underpowered) 'underpowered',
                            if (too_few) (if (isTRUE(r$estimable)) 'too_few_samples' else 'not_estimable'),
                            if (dropped) 'covariate_dropped', if (shift_note) 'subtype_shift',
                            if (same_cells) 'same_cells'),
                          collapse = ';')
        call[i] <- if (too_few || failed) 'Invalid'
                   else if (confounded || imbalance_caution || comp_shift) 'Caution'
                   else if (underpowered || few_testable) 'Underpowered'
                   else 'Adequate'
        reason[i] <- if (length(flags)) paste(flags, collapse = '; ') else 'adequate'
    }
    tab$call <- factor(call, levels = c('Adequate', 'Underpowered', 'Caution', 'Invalid'))
    tab$reason <- reason
    tab$flags <- codes
    S4Vectors::DataFrame(tab)
}

#' The confounding reason: each covariate past a threshold, whether it is in the
#' design or only screened, its metrics and, for a categorical one, its levels
#' per group (so a confounding from three samples reads as such). Falls back to
#' the maxima without per-covariate metrics (a hand-built design table)
#' @noRd
confounded_reason <- function(r, cov_metrics, th) {
    m <- if (is.null(cov_metrics)) NULL else cov_metrics[cov_metrics$comparison == r$comparison, , drop = FALSE]
    if (!is.null(m)) {
        m <- m[(!is.na(m$cramerV) & m$cramerV >= th$cramerV) | (!is.na(m$vif) & m$vif >= th$vif), , drop = FALSE]
    }
    if (is.null(m) || nrow(m) == 0) {
        return(sprintf('confounded (Cramer V %.2f, VIF %.1f%s)', r$max_cramerV, r$max_vif,
                       if (!is.na(r$max_smd) && r$max_smd > 0) sprintf(', SMD %.1f', r$max_smd) else ''))
    }
    parts <- vapply(seq_len(nrow(m)), function(k) {
        stats_txt <- c(if (m$role[k] == 'screened') 'screened, not adjusted',
                       if (!is.na(m$cramerV[k])) sprintf('Cramer V %.2f', m$cramerV[k]),
                       if (!is.na(m$smd[k])) sprintf('SMD %.1f', m$smd[k]),
                       sprintf('VIF %.1f', m$vif[k]),
                       if (!is.na(m$table[k])) m$table[k])
        sprintf('%s (%s)', m$covariate[k], paste(stats_txt, collapse = '; '))
    }, character(1))
    paste0('confounded: ', paste(parts, collapse = '; '))
}

#' The underpowered reason: the expected recall at the target, the effect size at
#' which the comparison would be adequate, and the per-gene alpha with the pi1
#' behind it (from the comparison's own BH discoveries, or fixed)
#' @noRd
underpowered_reason <- function(r) {
    out <- sprintf('underpowered (expected recall %.0f%% at log2FC %.2g', 100 * r$expected_recall, r$target_lfc)
    if (!is.null(r$lfc_adequate) && !is.na(r$lfc_adequate)) {
        out <- paste0(out, if (is.finite(r$lfc_adequate)) sprintf('; adequate from log2FC %.2g', r$lfc_adequate)
                           else '; not adequate at any effect size')
    }
    if (!is.null(r$alpha) && !is.na(r$alpha)) {
        pi1_src <- if (identical(r$pi1_rule, 'discoveries') && !is.na(r$n_discoveries)) {
            sprintf('pi1 %.2g%% from %d BH discoveries', 100 * r$pi1, r$n_discoveries)
        } else {
            sprintf('fixed pi1 %.2g', r$pi1)
        }
        out <- paste0(out, sprintf('; per-gene alpha %.2g, %s', r$alpha, pi1_src))
    }
    paste0(out, ')')
}

#' The minSamples threshold in effect (defaults merged with the user's)
#' @noRd
th_min_samples <- function(thresholds) utils::modifyList(defaultThresholds(), thresholds)$minSamples

#' Per-comparison error messages from the layer tables (`attr(, "errors")`), the
#' first one per comparison, prefixed with its layer
#' @noRd
layer_errors <- function(parts) {
    out <- character(0)
    for (layer in names(parts)) {
        e <- attr(parts[[layer]], 'errors')
        if (!length(e)) next
        new <- setdiff(names(e), names(out))
        out[new] <- paste0(layer, ': ', e[new])
    }
    out
}
